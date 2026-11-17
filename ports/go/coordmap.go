package gsq

import (
	"encoding/json"
	"fmt"
	"math"
	"sort"
)

// Coordinate maps (SPEC §9.1, informative). A valid certificate proves its piece table position by
// position: a piece [input k, a, b) that starts at output position o states that output symbols
// [o, o + b - a) equal symbols [a, b) of input k, and a literal piece states which symbols fill its
// output positions. Lift carries intervals of an input to the output through that map, Origin
// traces output intervals back to their sources; both are gl1seq.certify.lift and origin exactly.
// Only the positive answers are proven (an image holds the same symbols as its source, an input
// origin is where those symbols were copied from): that an interval has no image, or that output
// symbols come from letters, describes the piece table, not the sequences, since a certificate may
// restate unchanged sequence as letters and the same symbols may occur elsewhere in the output.
// The map proves identity of symbols under the stated correspondence, not homology.

// Interval is the half-open interval [start, end); it reads and writes as the JSON array
// [start, end].
type Interval [2]uint64

// UnmarshalJSON reads [start, end] (integers as JSON integers or strings of decimal digits).
func (iv *Interval) UnmarshalJSON(b []byte) error {
	var xs []json.RawMessage
	if err := json.Unmarshal(b, &xs); err != nil || len(xs) != 2 {
		return fmt.Errorf("intervals are [start, end) pairs")
	}
	for i := range xs {
		x, err := jsonUint(xs[i])
		if err != nil {
			return fmt.Errorf("interval: %v", err)
		}
		iv[i] = x
	}
	return nil
}

// Segment is one non-empty piece of a coordinate map: output symbols [Start, End) are the symbols
// [From, From + End - Start) of input number Input, or, with Input = -1, literal symbols (From 0).
// It reads and writes as the reference's tuple [start, end, input or null, from].
type Segment struct {
	Start, End uint64
	Input      int
	From       uint64
}

// MarshalJSON writes [start, end, input or null, from].
func (s Segment) MarshalJSON() ([]byte, error) {
	var in any
	if s.Input >= 0 {
		in = s.Input
	}
	return json.Marshal([]any{s.Start, s.End, in, s.From})
}

// UnmarshalJSON reads [start, end, input or null, from].
func (s *Segment) UnmarshalJSON(b []byte) error {
	var xs []json.RawMessage
	if err := json.Unmarshal(b, &xs); err != nil || len(xs) != 4 {
		return fmt.Errorf("a segment is [start, end, input or null, from]")
	}
	var out Segment
	var err error
	if out.Start, err = jsonUint(xs[0]); err == nil {
		if out.End, err = jsonUint(xs[1]); err == nil {
			out.From, err = jsonUint(xs[3])
		}
	}
	if err != nil {
		return fmt.Errorf("segment: %v", err)
	}
	if isNull(xs[2]) {
		out.Input = -1
	} else {
		k, err := jsonUint(xs[2])
		if err != nil || k > math.MaxInt32 {
			return fmt.Errorf("segment: bad input index")
		}
		out.Input = int(k)
	}
	*s = out
	return nil
}

// CoordinateMap verifies a certificate (VerifyCertificate) and returns its summary and its
// coordinate map: one segment per non-empty piece, in output order (gl1seq.certify.coordinate_map).
func CoordinateMap(c *Certificate) (*CertSummary, []Segment, error) {
	return CoordinateMapMax(c, Unbounded)
}

// CoordinateMapMax is CoordinateMap with the bounds of VerifyCertificateMax.
func CoordinateMapMax(c *Certificate, lim Limits) (*CertSummary, []Segment, error) {
	pc, err := parseCert(c)
	if err != nil {
		return nil, nil, err
	}
	s, err := verifyParsed(c, pc, lim)
	if err != nil {
		return nil, nil, err
	}
	return s, segmentsOf(c, pc), nil
}

// segmentsOf is the coordinate map of a verified certificate (gl1seq.certify._segments).
func segmentsOf(c *Certificate, pc *parsedCert) []Segment {
	out := []Segment{}
	var o uint64
	for i, p := range pc.pieces {
		if p.lit {
			if ln := uint64(len(p.codes)); ln > 0 {
				out = append(out, Segment{o, o + ln, -1, 0})
				o += ln
			}
			continue
		}
		if ln := p.end - p.start; ln > 0 {
			out = append(out, Segment{o, o + ln, int(c.Pieces[i].Input), p.start})
			o += ln
		}
	}
	return out
}

func checkIntervals(intervals []Interval) error {
	for _, iv := range intervals {
		if iv[0] > iv[1] {
			return errf(ErrCert, "intervals are [start, end) with start <= end")
		}
	}
	return nil
}

func intervalLess(a, b Interval) bool { return a[0] < b[0] || (a[0] == b[0] && a[1] < b[1]) }

// Lift returns the images in the output of intervals [a, b) of input number input, one list per
// interval, in output order: several when the input range was copied more than once, none when no
// piece copies it (gl1seq.certify.lift; no image is not a proof of absence). Strict: whole images
// only, an interval inside one copied piece (an empty interval has an image wherever it touches a
// copied piece); loose: every copied part, clipped, and no image for an empty interval.
func Lift(segments []Segment, intervals []Interval, input int, strict bool) ([][]Interval, error) {
	if err := checkIntervals(intervals); err != nil {
		return nil, err
	}
	type piece struct{ s, e, o uint64 } // input start, input end, output start
	var own []piece
	for _, sg := range segments {
		if input >= 0 && sg.Input == input {
			own = append(own, piece{sg.From, sg.From + (sg.End - sg.Start), sg.Start})
		}
	}
	sort.Slice(own, func(i, j int) bool {
		x, y := own[i], own[j]
		if x.s != y.s {
			return x.s < y.s
		}
		if x.e != y.e {
			return x.e < y.e
		}
		return x.o < y.o
	})
	reach := make([]uint64, len(own)) // the furthest input end so far
	for i, x := range own {
		reach[i] = x.e
		if i > 0 && reach[i-1] > reach[i] {
			reach[i] = reach[i-1]
		}
	}
	res := make([][]Interval, 0, len(intervals))
	for _, iv := range intervals {
		a, b := iv[0], iv[1]
		key := a // candidates start at or before a (strict) or before b (loose)
		if !strict && b > a {
			key = b - 1
		}
		imgs := []Interval{}
		j := sort.Search(len(own), func(i int) bool { return own[i].s > key }) - 1
		for ; j >= 0 && (reach[j] > a || (a == b && reach[j] == a)); j-- { // walk back while one can reach a
			x := own[j]
			if strict {
				if x.s <= a && b <= x.e && (a < b || x.s < x.e) {
					imgs = append(imgs, Interval{x.o + a - x.s, x.o + b - x.s})
				}
			} else if lo, hi := max(a, x.s), min(b, x.e); lo < hi {
				imgs = append(imgs, Interval{x.o + lo - x.s, x.o + hi - x.s})
			}
		}
		sort.Slice(imgs, func(i, j int) bool { return intervalLess(imgs[i], imgs[j]) })
		res = append(res, imgs)
	}
	return res, nil
}

// Origin returns where the output symbols of each interval [a, b) come from, in output order: the
// parts copied from an input as segments with that input and the input position of their start,
// the literal parts with input -1 (gl1seq.certify.origin).
func Origin(segments []Segment, intervals []Interval) ([][]Segment, error) {
	if err := checkIntervals(intervals); err != nil {
		return nil, err
	}
	res := make([][]Segment, 0, len(intervals))
	for _, iv := range intervals {
		a, b := iv[0], iv[1]
		parts := []Segment{}
		j := max(0, sort.Search(len(segments), func(i int) bool { return segments[i].Start > a })-1)
		for ; j < len(segments) && segments[j].Start < b; j++ {
			sg := segments[j]
			if lo, hi := max(a, sg.Start), min(b, sg.End); lo < hi {
				var from uint64
				if sg.Input >= 0 {
					from = sg.From + lo - sg.Start
				}
				parts = append(parts, Segment{lo, hi, sg.Input, from})
			}
		}
		res = append(res, parts)
	}
	return res, nil
}
