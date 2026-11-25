"""gl1-seq v3: canonical, versioned, verifiable biological sequences for EVM chains and agents.

Core objects
  * Anchored Merkle Sequence Tree (AMST): a canonical, history-independent Merkle tree over a
    sequence, with content-defined (k-mer anchored) leaves and content-defined grouping.
  * Sequence id = keccak256(0x02 | profile | 3 | n | top): one id per (profile, sequence),
    independent of how or where the bytes are stored or compressed.
  * Range proofs, record trees (collections, layers, deltas), derivation receipts, commits.
  * Canonical splices (gl1seq.splice): the tree of any piece table — an edit, slice, concatenation
    or rearrangement — built from the seams; splice certificates (gl1seq.certify) that prove such
    a relation from the seams alone; binary encodings (gl1seq.binary).
"""
from .alphabet import DNA, PROTEIN, RNA, TEXT, get_profile, normalize, render
from .hashing import KECCAK_BACKEND, K, SPEC_VERSION, keccak256
from .leafcodec import decode_leaf, encode_leaf, leaf_hash
from .proof import path_proof, prove, verify
from .tree import SeqTree, build, check_tree, edit, seq_id

__version__ = "5.11.19"

__all__ = [
    "DNA", "RNA", "PROTEIN", "TEXT", "get_profile", "normalize", "render",
    "K", "keccak256", "KECCAK_BACKEND", "SPEC_VERSION",
    "encode_leaf", "decode_leaf", "leaf_hash",
    "SeqTree", "build", "check_tree", "edit", "seq_id",
    "prove", "verify", "path_proof", "sequence",
]


def sequence(data, profile=DNA) -> SeqTree:
    """Normalize text/bytes and build its tree: `gl1seq.sequence('ACGT...').id`."""
    codes, _mask = normalize(data, profile)
    return build(codes, profile)
