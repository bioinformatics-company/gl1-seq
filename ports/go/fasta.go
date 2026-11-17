package gsq

import (
	"bufio"
	"compress/gzip"
	"errors"
	"io"
	"os"
	"strings"
	"unicode/utf8"
)

// FASTA reading with the record handling of gl1seq.fasta.read_fasta_full: lines split on '\n';
// a line starting with '>' opens a record whose name is the header (after '>', stripped) up to the
// first ASCII whitespace byte (space, \t, \n, \v, \f, \r: what samtools, minimap2 and BWA call the
// sequence; 3.3a5), "seq" when empty; every other non-blank line, stripped of ASCII whitespace at both
// ends, is appended to the current record; lines before the first header are ignored. Sequence
// bytes are returned raw (case and IUPAC letters kept); Normalize turns them into codes.

// pyStrip strips the bytes Python's bytes.strip() removes: space, \t, \n, \r, \x0b, \x0c.
func pyStrip(b []byte) []byte {
	isSp := func(c byte) bool { return c == ' ' || (c >= '\t' && c <= '\r') }
	i, j := 0, len(b)
	for i < j && isSp(b[i]) {
		i++
	}
	for j > i && isSp(b[j-1]) {
		j--
	}
	return b[i:j]
}

// asciiReplace decodes bytes as ASCII, replacing every byte >= 0x80 with U+FFFD (Python's
// decode("ascii", "replace")).
func asciiReplace(b []byte) string {
	var sb strings.Builder
	for _, c := range b {
		if c >= 0x80 {
			sb.WriteRune(utf8.RuneError) // U+FFFD
		} else {
			sb.WriteByte(c)
		}
	}
	return sb.String()
}

// ReadFASTA calls fn(name, description, raw sequence bytes) for every record of r. raw is only
// valid during the call.
func ReadFASTA(r io.Reader, fn func(name, desc string, raw []byte) error) error {
	br := bufio.NewReaderSize(r, 1<<16)
	var (
		name, desc string
		have       bool
		seq        []byte
		long       []byte
	)
	flush := func() error {
		if have {
			return fn(name, desc, seq)
		}
		return nil
	}
	for {
		line, err := br.ReadSlice('\n')
		if errors.Is(err, bufio.ErrBufferFull) {
			long = append(long[:0], line...)
			for errors.Is(err, bufio.ErrBufferFull) {
				line, err = br.ReadSlice('\n')
				long = append(long, line...)
			}
			line = long
		}
		if err != nil && err != io.EOF {
			return err
		}
		if len(line) > 0 {
			if line[0] == '>' {
				if e := flush(); e != nil {
					return e
				}
				header := asciiReplace(pyStrip(line[1:]))
				name, desc = header, ""
				if i := strings.IndexAny(header, " \t\n\v\f\r"); i >= 0 {
					name, desc = header[:i], header[i+1:]
				}
				if name == "" {
					name = "seq"
				}
				have = true
				seq = seq[:0]
			} else if s := pyStrip(line); len(s) > 0 {
				seq = append(seq, s...) // lines before the first header are dropped at the next one
			}
		}
		if err == io.EOF {
			break
		}
	}
	return flush()
}

// OpenFASTA opens a FASTA file, decompressing it when the name ends in ".gz" ("-" is stdin).
func OpenFASTA(path string) (io.ReadCloser, error) {
	if path == "-" {
		return io.NopCloser(os.Stdin), nil
	}
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	if !strings.HasSuffix(path, ".gz") {
		return f, nil
	}
	z, err := gzip.NewReader(f)
	if err != nil {
		f.Close()
		return nil, err
	}
	return struct {
		io.Reader
		io.Closer
	}{z, closers{z, f}}, nil
}

type closers []io.Closer

func (c closers) Close() error {
	var first error
	for _, x := range c {
		if err := x.Close(); err != nil && first == nil {
			first = err
		}
	}
	return first
}

// FastaRecord is the id of one FASTA record, computed as gl1seq.repo.Repo.add_fasta computes it.
type FastaRecord struct {
	Name    string
	Desc    string
	Profile Profile
	N       uint64
	ID      Hash
	Leaves  int
	Depth   int
	Mask    *Hash // MASK record-tree id of the soft-masked (lower-case) runs, if any
	View    *Hash // view id of the sequence with its soft-mask layer, if any
	Runs    int   // number of soft-masked runs
}

// FastaIDs computes the sequence id (and soft-mask layer and view ids) of every record of a FASTA
// stream, as gl1seq.repo.Repo.add_fasta does. fn, if not nil, is called for each record as soon as
// it is computed. Record names are not checked here: see AssemblyID.
func FastaIDs(r io.Reader, p Profile, fn func(*FastaRecord) error) ([]*FastaRecord, error) {
	var records []*FastaRecord
	err := ReadFASTA(r, func(name, desc string, raw []byte) error {
		codes, mask, err := Normalize(raw, p)
		if err != nil {
			return wrapf(ErrNormalize, err, "record %q", name)
		}
		t, err := Build(codes, p)
		if err != nil {
			return err
		}
		rec := &FastaRecord{Name: name, Desc: desc, Profile: p, N: t.N, ID: t.ID(),
			Leaves: len(t.Leaves()), Depth: t.Depth()}
		if len(mask) > 0 {
			mt, err := BuildMask(t, mask)
			if err != nil {
				return err
			}
			if mt != nil {
				mid := mt.ID()
				vid, err := ViewID(rec.ID, []Layer{{KindMask, mid}})
				if err != nil {
					return err
				}
				rec.Mask, rec.View, rec.Runs = &mid, &vid, len(MergeRuns(mask))
			}
		}
		records = append(records, rec)
		if fn != nil {
			return fn(rec)
		}
		return nil
	})
	return records, err
}

// AssemblyID is the id of the ASSEMBLY record tree of FASTA records (name, sequence id, length
// and soft-mask layer id, in file order), the "assembly_id" of gl1seq.repo.Repo.add_fasta.
// Like the reference, it rejects duplicate names and names that are not 1..255 printable ASCII
// bytes.
func AssemblyID(records []*FastaRecord) (Hash, error) {
	seen := map[string]bool{}
	recs := make([][]byte, 0, len(records))
	for _, r := range records {
		if seen[r.Name] {
			return Hash{}, errf(ErrRecord, "duplicate sequence name %q", r.Name)
		}
		seen[r.Name] = true
		ar, err := AssemblyRecord(r.Name, r.ID, r.N, r.Mask)
		if err != nil {
			return Hash{}, wrapf(ErrRecord, err, "sequence %q", r.Name)
		}
		recs = append(recs, ar)
	}
	t, err := BuildRTree(KindAssembly, recs, true)
	if err != nil {
		return Hash{}, err
	}
	return t.ID(), nil
}
