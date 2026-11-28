# pragma version ~=0.4.3
"""
@title  gl1-seq v3 trustless GA4GH refget aliases
@notice Computes the GA4GH refget digest (sha512t24u of the uppercase letters, "SQ." prefix) of a
        sequence registered in GsqStore, entirely on chain, in resumable steps, and records the
        alias both ways. Tools that speak refget, seqcol or VRS can then resolve a GenesisL1
        sequence by the identifier they already use, without trusting whoever registered it.
        Only sequences made entirely of letters A-Z have a refget digest (gaps or stops do not).
        Each caller runs its own job (nobody can reset or finish another's), a job must be begun
        and must have hashed every symbol before it finishes, and the first finished digest of a
        sequence is final (the digest is a function of the stored sequence, so every honest job
        computes the same value). by_refget keeps the first sequence that reached a digest; refget
        ids depend on letters only, so e.g. a protein and a DNA sequence spelled ACGT share one.
"""

interface Store:
    def sequences(arg0: bytes32) -> Seq: view
    def read(sid: bytes32, start: uint256, count: uint256) -> DynArray[uint256, 512]: view

interface Sha512:
    def iv() -> uint256[8]: pure
    def update_words(h: uint256[8], words: DynArray[uint256, 2048]) -> uint256[8]: pure
    def finalize_words(h: uint256[8], tail: uint256[4], total_len: uint256) -> bytes32[2]: pure
    def refget_id(digest24: bytes24) -> String[35]: pure

struct Seq:
    profile: uint8
    n: uint64
    top: bytes32
    registrant: address

struct Job:
    h: uint256[8]
    done: uint256
    n: uint256
    profile: uint256
    started: bool

STEP: constant(uint256) = 16384

store: public(Store)
sha: public(Sha512)
jobs: public(HashMap[bytes32, HashMap[address, Job]])   # (sequence id, caller) -> job
refget: public(HashMap[bytes32, bytes24])        # sequence id -> sha512t24u digest
by_refget: public(HashMap[bytes24, bytes32])     # sha512t24u digest -> sequence id

event RefgetAlias:
    sid: indexed(bytes32)
    digest: indexed(bytes24)
    refget_id: String[35]


@deploy
def __init__(store: address, sha: address):
    self.store = Store(store)
    self.sha = Sha512(sha)


@internal
@pure
def _table(profile: uint256) -> uint256:
    # letters for codes 0..31, most significant byte = code 0
    if profile == 1:
        return convert(b"\x00ACMGRSVTWYHKDBN\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00", uint256)
    if profile == 2:
        return convert(b"\x00ACMGRSVUWYHKDBN\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00\x00", uint256)
    if profile == 3:
        return convert(b"\x00ACDEFGHIKLMNPQRSTVWYBZJUOX\x00\x00\x00\x00\x00", uint256)
    return 0


@internal
@pure
def _letters(words: DynArray[uint256, 512], count: uint256, profile: uint256) -> DynArray[uint256, 512]:
    """Map packed codes to packed uppercase letters; every symbol must have a letter A-Z."""
    tab: uint256 = self._table(profile)
    out: DynArray[uint256, 512] = []
    left: uint256 = count
    for w: uint256 in words:
        c: uint256 = min(left, 32)
        v: uint256 = 0
        for k: uint256 in range(32):
            if k >= c:
                break
            code: uint256 = (w >> (248 - 8 * k)) & 255
            letter: uint256 = 0
            if profile == 4:
                letter = code
                assert letter >= 65 and letter <= 90, "refget: TEXT symbol is not A-Z"
            else:
                assert code < 32, "refget: code"
                letter = (tab >> (248 - 8 * code)) & 255
                assert letter != 0, "refget: gap or stop has no refget letter"
            v = v | (letter << (248 - 8 * k))
        out.append(v)
        left -= c
    return out


@external
def begin(sid: bytes32):
    s: Seq = staticcall self.store.sequences(sid)
    assert s.top != empty(bytes32), "unknown sequence"
    self.jobs[sid][msg.sender] = Job(h=staticcall self.sha.iv(), done=0, n=convert(s.n, uint256),
                                     profile=convert(s.profile, uint256), started=True)


@external
def step(sid: bytes32, rounds: uint256) -> uint256:
    """
    @notice Hash up to `rounds` x 16384 more symbols (whole 128-byte blocks only). Returns the
            number of symbols hashed so far. Call until n - done < 128, then finish().
    """
    j: Job = self.jobs[sid][msg.sender]
    assert j.started and j.done + 128 <= j.n, "nothing to step"
    for _r: uint256 in range(64):
        if _r >= rounds:
            break
        avail: uint256 = j.n - j.done
        take: uint256 = min(STEP, avail - avail % 128)
        if take == 0:
            break
        codes: DynArray[uint256, 512] = staticcall self.store.read(sid, j.done, take)
        letters: DynArray[uint256, 512] = self._letters(codes, take, j.profile)
        words: DynArray[uint256, 2048] = []
        for x: uint256 in letters:
            words.append(x)
        j.h = staticcall self.sha.update_words(j.h, words)
        j.done += take
    self.jobs[sid][msg.sender] = j
    return j.done


@external
def finish(sid: bytes32) -> bytes24:
    j: Job = self.jobs[sid][msg.sender]
    assert j.started, "begin first"
    assert j.n - j.done < 128, "step first"
    tail: uint256[4] = empty(uint256[4])
    r: uint256 = j.n - j.done
    if r > 0:
        codes: DynArray[uint256, 512] = staticcall self.store.read(sid, j.done, r)
        letters: DynArray[uint256, 512] = self._letters(codes, r, j.profile)
        for k: uint256 in range(4):
            if k < len(letters):
                tail[k] = letters[k]
    d: bytes32[2] = staticcall self.sha.finalize_words(j.h, tail, j.n)
    digest: bytes24 = convert(slice(d[0], 0, 24), bytes24)
    self.jobs[sid][msg.sender] = empty(Job)
    if self.refget[sid] == empty(bytes24):
        self.refget[sid] = digest
        if self.by_refget[digest] == empty(bytes32):
            self.by_refget[digest] = sid
        log RefgetAlias(sid=sid, digest=digest, refget_id=staticcall self.sha.refget_id(digest))
    return digest


@external
@view
def refget_id(sid: bytes32) -> String[35]:
    d: bytes24 = self.refget[sid]
    assert d != empty(bytes24), "no alias"
    return staticcall self.sha.refget_id(d)
