"""Fetch the whole-genome runs' public inputs (bench/home/sources.json), each into its own new
directory, recording its SHA-256 the first time (DATA_DIR/sources.lock.json) and refusing a file
whose hash differs later. Downloads are untrusted data: nothing is executed from them, and the
scripts that read them run with python3 -I.

1000 Genomes files (the CRAMs, the CRAMs' reference) come from their copy on AWS Open Data first,
then from EBI; a CRAM is checked against the MD5 its EBI index gives. A large file comes over several
connections at once, with a progress line every 30 s.

A transfer is checked against the length the server announces. One cut short is resumed where it
stopped (HTTP Range; EBI's FTP trees, where the 1000 Genomes CRAMs live, are fetched over HTTPS for
that, with the FTP address as a fallback), up to five times; a transfer that still fails is removed
together with the new directory it was written into (which holds nothing else) and tried again in a
fresh directory, up to three times, so a retry never meets someone else's half-written file.

Once a source resolved from a listing (the panel's files, a sample's CRAM) is in the lock with every
file present, the listing is not read again: the lock is the record of what this campaign used
(--refresh reads it again and fetches what is new).

GIAB's files (5.11) come from its bucket on AWS Open Data or from NCBI's copy of the same tree,
whichever answers. A source with "samples" names each sample's files (reads:HG002); one marked
"optional" that cannot be fetched is reported and left out, and the run goes on.

Usage: python3 -I fetch.py DATA_DIR NAME [NAME ...]   (NAME: a key of sources.json, such as
       reference, reference_grc_v2, grc_exclusions, truth_HG002, or sample:SAMPLE, reads:SAMPLE)
       --list: print what would be fetched, download nothing."""
import hashlib
import http.client
import json
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
ATTEMPTS = 3
RESUMES = 5
PAUSE = 10                                           # seconds before a resume, growing with each
PROGRESS = 30                                        # seconds between progress lines
EBI_FTP = ("ftp.sra.ebi.ac.uk", "ftp.1000genomes.ebi.ac.uk", "ftp.ebi.ac.uk")
SEGMENTS = 8                                         # connections at once for a large file
PARALLEL_MIN = 64 << 20                              # files smaller than this come in one connection
# the 1000 Genomes data on AWS Open Data (the same files as EBI's FTP tree; often much faster from a
# home connection); a placeholder of zero bytes there (the phased panel) falls back to EBI
S3 = "https://1000genomes.s3.amazonaws.com/"
# GIAB's release tree: its bucket on AWS Open Data and NCBI's FTP server hold the same files
GIAB = ("https://giab.s3.amazonaws.com/", "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/")
EXPECTED_MD5 = {}                                    # url -> MD5 from the index that named it


def mirrors(url):
    """The AWS copies of a 1000 Genomes file at EBI: the CRAMs (ENA run folders) and the FTP tree."""
    m = re.match(r"(?:ftp|https?)://ftp\.sra\.ebi\.ac\.uk/vol1/run/[^/]+/(ERR\d+)/([^/]+)$", url)
    if m:
        return [S3 + "1000G_2504_high_coverage/data/%s/%s" % m.groups(),
                S3 + "1000G_2504_high_coverage/additional_698_related/data/%s/%s" % m.groups()]
    m = re.match(r"(?:ftp|https?)://ftp\.1000genomes\.ebi\.ac\.uk/vol1/ftp/(?:data_collections/)?(.+)$", url)
    if m:
        return [S3 + m.group(1)]
    return []


def candidates(url):
    """The addresses to try for `url`: the AWS copy of a 1000 Genomes file, then EBI's FTP trees over
    HTTPS (a broken transfer resumes), then the address itself."""
    for host in EBI_FTP:
        for scheme in ("ftp://", "http://", "https://"):
            if url.startswith(scheme + host + "/"):
                https = "https://" + url[len(scheme):]
                return mirrors(url) + [https] + ([url] if url != https else [])
    for here, there in (GIAB, GIAB[::-1]):
        if url.startswith(here):
            return [url, there + url[len(here):]]
    return [url]


def request(url, headers=None):
    """A request for `url`. Google Cloud Storage decompresses an object stored with
    Content-Encoding: gzip on the way out, without ranges or a length, unless the client says it
    takes gzip: there, and only there, we say so, and get the stored bytes."""
    req = urllib.request.Request(url, headers=headers or {})
    if "//storage.googleapis.com/" in url:
        req.add_header("Accept-Encoding", "gzip")
    return req


def sha256_file(path):
    return hashes(path)[0]


def hashes(path):
    """(SHA-256, MD5) of a file in one pass."""
    h, m = hashlib.sha256(), hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
            m.update(chunk)
    return h.hexdigest(), m.hexdigest()


def _segment(url, path, start, end, timeout, resumes, done, lock, stop):
    """Bytes [start, end) of `url` written in place into `path`, resumed where a transfer broke."""
    pos = start
    for attempt in range(resumes + 1):
        req = request(url, {"Range": "bytes=%d-%d" % (pos, end - 1)})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                if getattr(r, "status", 200) != 206:
                    raise IOError("the server sent the whole file for a range request")
                fd = os.open(path, os.O_WRONLY)
                try:
                    while pos < end:
                        if stop.is_set():
                            raise Refused("stopped")
                        chunk = r.read(min(1 << 20, end - pos))
                        if not chunk:
                            break
                        os.pwrite(fd, chunk, pos)
                        pos += len(chunk)
                        with lock:
                            done[0] += len(chunk)
                finally:
                    os.close(fd)
            if pos >= end:
                return
        except (OSError, http.client.HTTPException):
            if attempt == resumes or stop.is_set():
                raise
        if stop.is_set():
            raise Refused("stopped")
        time.sleep(min(60, PAUSE * (attempt + 1)))
    raise IOError("bytes %d-%d stopped at %d" % (start, end, pos))


def _parallel(url, path, total, timeout, resumes, name):
    """`total` bytes of `url` into `path` over SEGMENTS connections at once, with progress lines."""
    import threading
    from concurrent.futures import ThreadPoolExecutor, wait
    with open(path, "wb") as f:
        f.truncate(total)
    step = -(-total // SEGMENTS)
    done, lock, t0, stop = [0], threading.Lock(), time.time(), threading.Event()
    with ThreadPoolExecutor(SEGMENTS) as ex:
        futs = [ex.submit(_segment, url, path, a, min(total, a + step), timeout, resumes, done, lock, stop)
                for a in range(0, total, step)]
        try:
            while True:
                finished, pending = wait(futs, timeout=PROGRESS)
                bad = [f.exception() for f in finished if f.exception()]
                if bad:
                    raise bad[0]
                if not pending:
                    break
                print("  %s: %.0f of %.0f MB, %.1f MB/s (%d connections)" % (
                    name, done[0] / 1e6, total / 1e6, done[0] / 1e6 / max(1e-9, time.time() - t0), SEGMENTS),
                    flush=True)
        except BaseException:                        # a failed connection or Ctrl-c: the others stop too
            stop.set()
            raise


class Refused(Exception):
    """A source that does not hold the file (missing, a placeholder, another file): try the next."""


def download(url, dest_dir, timeout=120, resumes=RESUMES, md5=None):
    """(path, sha256, bytes) of `url` written into the new directory `dest_dir`. A large file comes
    over SEGMENTS connections at once when the server takes byte ranges; otherwise in one, a transfer
    cut short resuming where it stopped (HTTP Range), up to `resumes` times (a server that ignores
    the range sends the whole file again). A missing file (HTTP 4xx), one announced as empty (a
    mirror's placeholder) and one whose MD5 differs from `md5` (the index's) are refused at once.
    On failure the directory (holding only this partial file) is removed and the error raised."""
    os.makedirs(dest_dir, exist_ok=False)            # a new directory per download
    name = url.rstrip("/").rsplit("/", 1)[-1]
    path = os.path.join(dest_dir, name)
    web = url.startswith(("http://", "https://"))
    total = parallel = None
    try:
        for attempt in range(resumes + 1):
            have = os.path.getsize(path) if os.path.exists(path) else 0
            if total is not None and have >= total:
                break
            req = request(url)
            if have and web:
                req.add_header("Range", "bytes=%d-" % have)
            try:
                with urllib.request.urlopen(req, timeout=timeout) as r:
                    if have and getattr(r, "status", 200) != 206:
                        have = 0                     # the whole file again
                    cr, cl = r.headers.get("Content-Range"), r.headers.get("Content-Length")
                    if cr and "/" in cr and cr.rsplit("/", 1)[1].strip().isdigit():
                        total = int(cr.rsplit("/", 1)[1])
                    elif cl and cl.strip().isdigit():
                        total = have + int(cl)
                    if total == 0:
                        raise Refused("announced as empty (a placeholder)")
                    if (web and not have and total and total >= PARALLEL_MIN and SEGMENTS > 1
                            and (r.headers.get("Accept-Ranges") or "").strip().lower() == "bytes"):
                        parallel = total             # this response is closed unread
                    else:
                        with open(path, "ab" if have else "wb") as f:
                            t0 = shown = time.time()
                            done0 = done = have
                            for chunk in iter(lambda: r.read(1 << 22), b""):
                                f.write(chunk)
                                done += len(chunk)
                                if time.time() - shown >= PROGRESS:      # a long download is visibly alive
                                    shown = time.time()
                                    print("  %s: %.0f%s MB, %.1f MB/s" % (
                                        name, done / 1e6, " of %.0f" % (total / 1e6) if total else "",
                                        (done - done0) / 1e6 / max(1e-9, shown - t0)), flush=True)
            except urllib.error.HTTPError as e:
                if 400 <= e.code < 500:
                    raise Refused("HTTP %d" % e.code) from None
                if attempt == resumes:
                    raise
                print("  transfer broken (%s): resuming" % e, flush=True)
                time.sleep(min(60, PAUSE * (attempt + 1)))
                continue
            except (OSError, http.client.HTTPException) as e:     # URLError and timeouts are OSErrors
                got = os.path.getsize(path) if os.path.exists(path) else 0
                if attempt == resumes or not web:
                    raise
                print("  transfer broken at %d bytes (%s): resuming" % (got, e), flush=True)
                time.sleep(min(60, PAUSE * (attempt + 1)))
                continue
            if parallel:
                _parallel(url, path, parallel, timeout, resumes, name)
                break
            got = os.path.getsize(path)
            if total is None or got == total:
                break
            if got > total:
                raise IOError("received %d bytes, %d announced" % (got, total))
            if attempt == resumes or not web:
                break
            print("  short transfer, %d of %d bytes: resuming" % (got, total), flush=True)
        n = os.path.getsize(path)
        if total is not None and n != total:
            raise IOError("short transfer: %d of %d bytes" % (n, total))
        if n == 0:
            raise Refused("an empty file (a placeholder)")
        if name.endswith((".gz", ".bgz")):
            with open(path, "rb") as f:
                if f.read(2) != b"\x1f\x8b":         # a server that decompressed on the way, or an error page
                    raise Refused("named .gz but not gzip data")
        sha, m = hashes(path)
        if md5 and m != md5.lower():
            raise Refused("MD5 %s, the index says %s" % (m, md5))
    except BaseException:
        shutil.rmtree(dest_dir, ignore_errors=True)
        raise
    return path, sha, n


def resolve(entry, sample=None):
    if "url" in entry:
        return [entry["url"]]
    if "urls" in entry:
        return list(entry["urls"])
    if "samples" in entry:                           # each sample's own files (reads:HG002)
        if sample not in entry["samples"]:
            raise SystemExit("no sample %r in this source (it has %s)" % (sample, ", ".join(sorted(entry["samples"]))))
        return list(entry["samples"][sample])
    listings = entry["listing"] if isinstance(entry["listing"], list) else [entry["listing"]]
    pat = re.compile(entry["pattern"].replace("{SAMPLE}", re.escape(sample or "")), re.M)
    out, errors = [], []
    for lst in listings:
        try:
            text = read_listing(lst)
        except Refused as e:                         # the other listings may still name what is wanted
            errors.append(str(e))
            print("  %s" % e, flush=True)
            continue
        if lst.endswith(".index"):
            for m in pat.finditer(text):
                out.append(m.group("url"))
                line = text[m.start():text.find("\n", m.start()) if "\n" in text[m.start():] else len(text)]
                f = line.split("\t")
                if len(f) > 1 and re.fullmatch(r"[0-9a-fA-F]{32}", f[1]):
                    EXPECTED_MD5[m.group("url")] = f[1].lower()
        else:                                        # an HTML directory listing
            for href in re.findall(r'href="([^"]+)"', text):
                if pat.search(href):
                    out.append(lst.rstrip("/") + "/" + href.rsplit("/", 1)[-1])
    out = sorted(set(out))
    if not out:
        raise SystemExit("nothing in %s matches %s%s: update sources.json from %s" % (
            listings, entry["pattern"], " (%s)" % "; ".join(errors) if errors else "", entry["page"]))
    return out


def read_listing(lst):
    """The text of a listing: an index file from its AWS copy first, then EBI over HTTPS, then the
    address itself; a directory listing (HTML, ending in /) from EBI only. Refused if none answers."""
    tries = [u for u in candidates(lst) if lst.endswith(".index") or not u.startswith(S3)]
    errs = []
    for u in tries:
        try:
            with urllib.request.urlopen(u, timeout=120) as r:
                return r.read().decode(errors="replace")
        except (OSError, http.client.HTTPException) as e:
            errs.append("%s: %s" % (u, e))
    raise Refused("could not read the listing %s (%s)" % (lst, "; ".join(errs)))


def new_dir(data, key, sample, i):
    """A directory name no earlier attempt used: the source, the sample, the file's place in its
    entry, the time and a counter."""
    stem = "%s%s_%d_%s" % (key, ("_" + sample) if sample else "", i, time.strftime("%Y%m%d-%H%M%S"))
    k = 0
    while os.path.exists(os.path.join(data, "%s_%d" % (stem, k))):
        k += 1
    return os.path.join(data, "%s_%d" % (stem, k))


def fetch_one(data, key, sample, i, url, entry):
    """Download `url` with retries (and GitHub's fallback branch once); returns (path, sha, bytes)."""
    urls = candidates(url)
    fb = entry.get("fallback_branch")
    if fb and "/main/" in url:
        urls.append(url.replace("/main/", "/%s/" % fb))
    last = None
    for attempt in range(1 if entry.get("optional") else ATTEMPTS):
        for u in urls:
            try:
                return download(u, new_dir(data, key, sample, i), md5=EXPECTED_MD5.get(url))
            except KeyboardInterrupt:
                raise
            except Refused as e:
                last = "%s: %s" % (u, e)
                print("  not from %s (%s); trying the next source" % (u, e), flush=True)
            except Exception as e:                  # noqa: BLE001 - reported below, then retried
                last = "%s: %s" % (u, e)
                print("  attempt %d failed: %s" % (attempt + 1, last), flush=True)
        if attempt + 1 < ATTEMPTS:
            time.sleep(3 * PAUSE * (attempt + 1))
    if entry.get("optional"):
        raise Refused(last or "not fetched")
    raise SystemExit("%s (after %d attempts; see %s)" % (last, ATTEMPTS, entry.get("page", "sources.json")))


def main():
    args = [x for x in sys.argv[1:] if x not in ("--list", "--refresh")]
    dry, refresh = "--list" in sys.argv[1:], "--refresh" in sys.argv[1:]
    if len(args) < 2:
        raise SystemExit(__doc__)
    data, names = args[0], args[1:]
    with open(os.path.join(HERE, "sources.json")) as f:
        sources = json.load(f)
    lock_path = os.path.join(data, "sources.lock.json")
    lock = {}
    if os.path.exists(lock_path):
        with open(lock_path) as f:
            lock = json.load(f)
    os.makedirs(data, exist_ok=True)
    for spec in names:
        key, _, sample = spec.partition(":")
        if key not in sources or key.startswith("_"):
            raise SystemExit("no source %r in sources.json" % key)
        have = [u for u, v in lock.items() if v["source"] == key and v.get("sample") == (sample or None)]
        if "listing" in sources[key] and have and not refresh and all(os.path.exists(lock[u]["path"]) for u in have):
            print("have %d file(s) of %s%s (from the lock)" % (len(have), key, ":" + sample if sample else ""))
            continue
        urls = resolve(sources[key], sample)
        for i, url in enumerate(urls):
            if dry:
                print(key, url, "pinned" if url in lock else "not yet pinned")
                continue
            if url in lock and os.path.exists(lock[url]["path"]):
                print("have", url)
                continue
            print("download", url, flush=True)
            t0 = time.time()
            try:
                path, sha, n = fetch_one(data, key, sample, i, url, sources[key])
            except Refused as e:                     # an optional source: said, and left out
                print("optional source %s not fetched (%s): left out" % (key, e), flush=True)
                continue
            if url in lock and lock[url]["sha256"] != sha:
                raise SystemExit("%s changed since it was first fetched (%s, now %s): refused (the new file stays in %s)"
                                 % (url, lock[url]["sha256"], sha, os.path.dirname(path)))
            lock[url] = {"path": path, "sha256": sha, "bytes": n, "source": key, "sample": sample or None,
                         "fetched": time.strftime("%Y-%m-%dT%H:%M:%S")}
            with open(lock_path + ".tmp", "w") as f:
                json.dump(lock, f, indent=1)
            os.replace(lock_path + ".tmp", lock_path)
            print("fetched", url, sha, "%.1f MB in %.0f s" % (n / 1e6, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
