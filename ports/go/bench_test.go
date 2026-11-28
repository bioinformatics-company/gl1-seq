package gsq

import (
	"encoding/json"
	"testing"
)

// go test -run '^$' -bench . -benchmem

func vector150k(b *testing.B) []byte {
	b.Helper()
	var seqs []seqVector
	core(b, "sequences", &seqs)
	for _, s := range seqs {
		if s.N == 150000 {
			return mustNorm(b, recipe(b, s.Pieces), DNA)
		}
	}
	b.Fatal("no 150,000-symbol sequence in the core vectors")
	return nil
}

// BenchmarkBuild150k builds the tree of the 150,000-symbol DNA vector sequence.
func BenchmarkBuild150k(b *testing.B) {
	codes := vector150k(b)
	b.SetBytes(int64(len(codes)))
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		if _, err := Build(codes, DNA); err != nil {
			b.Fatal(err)
		}
	}
}

// BenchmarkBuild16M builds the tree of 16 million random nucleotides.
func BenchmarkBuild16M(b *testing.B) {
	codes := randomDNA(3, 16<<20)
	b.SetBytes(int64(len(codes)))
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		if _, err := Build(codes, DNA); err != nil {
			b.Fatal(err)
		}
	}
}

// BenchmarkKeccak256 hashes 16 KiB blocks.
func BenchmarkKeccak256(b *testing.B) {
	buf := make([]byte, 16384)
	b.SetBytes(int64(len(buf)))
	for i := 0; i < b.N; i++ {
		K(buf)
	}
}

// BenchmarkVerifyRange verifies a 1,000-symbol range proof of the 150k vector sequence.
func BenchmarkVerifyRange(b *testing.B) {
	t, _ := Build(vector150k(b), DNA)
	pr, _ := Prove(t, 75000, 76000)
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		if _, err := VerifyRange(pr); err != nil {
			b.Fatal(err)
		}
	}
}

// spliceCertificate returns an accepted certificate of splice_vectors.json by name.
func spliceCertificate(b *testing.B, name string) *Certificate {
	b.Helper()
	var v struct {
		Accept []struct {
			Name        string
			Certificate json.RawMessage
		}
	}
	spliceVec(b, "certificates", &v)
	for _, x := range v.Accept {
		if x.Name == name {
			c, err := ParseCertificate(x.Certificate)
			if err != nil {
				b.Fatal(err)
			}
			return c
		}
	}
	b.Fatalf("no certificate %q in the splice vectors", name)
	return nil
}

func benchVerifyCertificate(b *testing.B, name string) {
	c := spliceCertificate(b, name)
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		if _, err := VerifyCertificate(c); err != nil {
			b.Fatal(err)
		}
	}
}

// BenchmarkVerifyCertificateSNV verifies the certificate of one substitution in the 6-Mb vector
// input of depth 3 (6 nodes, 2 leaves).
func BenchmarkVerifyCertificateSNV(b *testing.B) { benchVerifyCertificate(b, "snv_depth3") }

// BenchmarkVerifyCertificate3Edits verifies the certificate of three edits in the 2.3-Mb vector
// input (8 nodes, 6 leaves).
func BenchmarkVerifyCertificate3Edits(b *testing.B) { benchVerifyCertificate(b, "three_edits") }

// BenchmarkDecodeCertificate decodes the binary form of the text_concat certificate.
func BenchmarkDecodeCertificate(b *testing.B) {
	bin, err := EncodeCertificate(spliceCertificate(b, "text_concat"))
	if err != nil {
		b.Fatal(err)
	}
	b.SetBytes(int64(len(bin)))
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		if _, err := DecodeCertificate(bin); err != nil {
			b.Fatal(err)
		}
	}
}
