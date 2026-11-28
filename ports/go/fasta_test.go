package gsq

import (
	"reflect"
	"strings"
	"testing"
)

// Record names end at the first ASCII whitespace byte, as samtools faidx, minimap2 and BWA name
// sequences and as gl1seq.fasta.read_fasta_full reads them (3.3a5); other control bytes stay.
func TestReadFASTANames(t *testing.T) {
	in := "junk\n>chr1  AC:CM000663.2  LN:9\nACG\n>t1\tdesc\r\nA\n>t2\vx\nC\n>t3\fy\nG\n>t4\rz\nT\n>t5\x1cno\nA\n>\nN\n"
	type rec struct{ Name, Desc, Raw string }
	var got []rec
	err := ReadFASTA(strings.NewReader(in), func(name, desc string, raw []byte) error {
		got = append(got, rec{name, desc, string(raw)})
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	want := []rec{{"chr1", " AC:CM000663.2  LN:9", "ACG"}, {"t1", "desc", "A"}, {"t2", "x", "C"}, {"t3", "y", "G"},
		{"t4", "z", "T"}, {"t5\x1cno", "", "A"}, {"seq", "", "N"}}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("got %q, want %q", got, want)
	}
	// stripped first; each byte >= 0x80 is one U+FFFD (a UTF-8 no-break space does not end a name)
	got = nil
	in = ">  \tlead d \nA\n>chr\xc3\xa9 x\nC\n>u\xc2\xa0v\nG\n> \t \r\nT\n"
	if err := ReadFASTA(strings.NewReader(in), func(name, desc string, raw []byte) error {
		got = append(got, rec{name, desc, string(raw)})
		return nil
	}); err != nil {
		t.Fatal(err)
	}
	want = []rec{{"lead", "d", "A"}, {"chr��", "x", "C"}, {"u��v", "", "G"}, {"seq", "", "T"}}
	if !reflect.DeepEqual(got, want) {
		t.Fatalf("got %q, want %q", got, want)
	}
}
