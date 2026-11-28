package gsq

// Commits and views (SPEC §8.3, §10.1); metadata digests are in canonjson.go.
//
//	meta digest = K(0x08 | canonical JSON)
//	pd_0 = 0^32;  pd_i = K(pd_{i-1} | parent_i)
//	commit id   = K(0x06 | tree:32 | n_parents:u8 | pd:32 | author:20 | time:u64 | meta:32)
//	view id     = K(0x04 | seq id:32 | n_layers:u8 | n_layers x (layer_kind:u8 | rtree id:32))

// MaxParents is the largest number of parents a commit may have.
const MaxParents = 8

// ParentsDigest is the hash chain pd over the parents (pd_0 = 0^32, pd_i = K(pd_{i-1} | p_i)).
func ParentsDigest(parents []Hash) Hash {
	var pd Hash
	for _, p := range parents {
		pd = K(pd[:], p[:])
	}
	return pd
}

// CommitID is K(0x06 | tree | n_parents | pd | author | time:u64 | meta).
func CommitID(tree Hash, parents []Hash, author [20]byte, t uint64, meta Hash) (Hash, error) {
	if len(parents) > MaxParents {
		return Hash{}, errf(ErrMeta, "at most %d parents", MaxParents)
	}
	pd := ParentsDigest(parents)
	return K([]byte{DCommit}, tree[:], []byte{byte(len(parents))}, pd[:], author[:], u64be(t), meta[:]), nil
}

// Layer is one annotation layer of a view.
type Layer struct {
	Kind int
	ID   Hash
}

// ViewID is K(0x04 | seq | n_layers | n_layers x (kind | rtree id)).
func ViewID(seq Hash, layers []Layer) (Hash, error) {
	if len(layers) > 255 {
		return Hash{}, errf(ErrMeta, "too many layers")
	}
	var k Keccak
	k.Write([]byte{DView})
	k.Write(seq[:])
	k.WriteByte(byte(len(layers)))
	for _, l := range layers {
		if l.Kind < 0 || l.Kind > 255 {
			return Hash{}, errf(ErrMeta, "layer kind out of range")
		}
		k.WriteByte(byte(l.Kind))
		k.Write(l.ID[:])
	}
	return k.Sum(), nil
}
