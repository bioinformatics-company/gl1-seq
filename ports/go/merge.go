package gsq

import (
	"bytes"
	"sort"
)

// Three-way merges at symbol resolution (SPEC §10.2, informative), a port of
// gl1seq.delta.merge3.

// Interacts reports whether two edits from different sides must be resolved together:
// overlapping replaced spans, an insertion strictly inside the other's span, or spans that touch
// (share an end point) while both insert something.
func Interacts(x, y Edit) bool {
	xs, xe, ys, ye := x.Pos, x.Pos+x.Del, y.Pos, y.Pos+y.Del
	if x.Del > 0 && y.Del > 0 && xs < ye && ys < xe {
		return true
	}
	if (x.Del == 0 && ys < xs && xs < ye) || (y.Del == 0 && xs < ys && ys < xe) {
		return true
	}
	return len(x.Ins) > 0 && len(y.Ins) > 0 && max(xs, ys) <= min(xe, ye)
}

// Conflict is one unresolved region of a three-way merge.
type Conflict struct {
	Start, End int
	Base       []byte
	Ours       []byte
	Theirs     []byte
	Positions  []int // for equal-length rewrites: the positions where all three differ
}

// Merge3 merges two scripts on one base. Interacting edits form clusters; a cluster touched by
// one side is taken as is; identical rewrites merge; equal-length rewrites merge position by
// position; anything else is a conflict unless prefer is "ours" or "theirs". It returns the
// merged canonical script, or nil and the conflicts.
func Merge3(base []byte, ours, theirs []Edit, prefer string) ([]Edit, []Conflict, error) {
	o, err := Canonicalize(ours, len(base))
	if err != nil {
		return nil, nil, err
	}
	t, err := Canonicalize(theirs, len(base))
	if err != nil {
		return nil, nil, err
	}
	type item struct {
		e    Edit
		side int
	}
	items := make([]item, 0, len(o)+len(t))
	for _, e := range o {
		items = append(items, item{e, 0})
	}
	for _, e := range t {
		items = append(items, item{e, 1})
	}
	sort.SliceStable(items, func(i, j int) bool {
		a, b := items[i], items[j]
		if a.e.Pos != b.e.Pos {
			return a.e.Pos < b.e.Pos
		}
		if a.e.Pos+a.e.Del != b.e.Pos+b.e.Del {
			return a.e.Pos+a.e.Del < b.e.Pos+b.e.Del
		}
		return a.side < b.side
	})
	parent := make([]int, len(items))
	for i := range parent {
		parent[i] = i
	}
	find := func(i int) int {
		for parent[i] != i {
			parent[i] = parent[parent[i]]
			i = parent[i]
		}
		return i
	}
	for i, it := range items {
		end := it.e.Pos + it.e.Del
		for j := i + 1; j < len(items) && items[j].e.Pos <= end; j++ {
			if items[j].side != it.side && Interacts(it.e, items[j].e) {
				parent[find(j)] = find(i)
			}
		}
	}
	var order []int
	clusters := map[int][]item{}
	for i, it := range items {
		r := find(i)
		if _, ok := clusters[r]; !ok {
			order = append(order, r)
		}
		clusters[r] = append(clusters[r], it)
	}
	sort.SliceStable(order, func(a, b int) bool {
		x, y := clusters[order[a]][0].e, clusters[order[b]][0].e
		if x.Pos != y.Pos {
			return x.Pos < y.Pos
		}
		return x.Del < y.Del
	})
	var result []Edit
	var conflicts []Conflict
	for _, r := range order {
		members := clusters[r]
		oneSide := true
		for _, m := range members {
			if m.side != members[0].side {
				oneSide = false
			}
		}
		if oneSide {
			for _, m := range members {
				result = append(result, m.e)
			}
			continue
		}
		S, E := members[0].e.Pos, members[0].e.Pos+members[0].e.Del
		var mine, other []Edit
		for _, m := range members {
			S = min(S, m.e.Pos)
			E = max(E, m.e.Pos+m.e.Del)
			if m.side == 0 {
				mine = append(mine, m.e)
			} else {
				other = append(other, m.e)
			}
		}
		baseR := base[S:E]
		shifted := func(es []Edit) []Edit {
			out := make([]Edit, len(es))
			for i, e := range es {
				out[i] = Edit{e.Pos - S, e.Del, e.Ins}
			}
			return out
		}
		oR, err := Apply(baseR, shifted(mine))
		if err != nil {
			return nil, nil, err
		}
		tR, err := Apply(baseR, shifted(other))
		if err != nil {
			return nil, nil, err
		}
		if bytes.Equal(oR, tR) {
			result = append(result, mine...)
			continue
		}
		if len(baseR) == len(oR) && len(oR) == len(tR) {
			merged := append([]byte(nil), baseR...)
			var bad []int
			for k := range baseR {
				b, ov, tv := baseR[k], oR[k], tR[k]
				switch {
				case ov == tv || tv == b:
					merged[k] = ov
				case ov == b:
					merged[k] = tv
				default:
					bad = append(bad, S+k)
					if prefer == "theirs" {
						merged[k] = tv
					} else {
						merged[k] = ov
					}
				}
			}
			if len(bad) > 0 && prefer == "" {
				conflicts = append(conflicts, Conflict{S, E, baseR, oR, tR, bad})
				continue
			}
			for k := range baseR {
				if merged[k] != baseR[k] {
					result = append(result, Edit{S + k, 1, []byte{merged[k]}})
				}
			}
			continue
		}
		switch prefer {
		case "ours":
			result = append(result, mine...)
		case "theirs":
			result = append(result, other...)
		default:
			conflicts = append(conflicts, Conflict{Start: S, End: E, Base: baseR, Ours: oR, Theirs: tR})
		}
	}
	if len(conflicts) > 0 {
		return nil, conflicts, nil
	}
	merged, err := Canonicalize(result, len(base))
	return merged, nil, err
}
