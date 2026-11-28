# pragma version ~=0.4.3
"""
@title  gl1-seq v3 version control: commits and refs (git for sequences, on chain)
@notice A commit points at a registered tree (a sequence, a record tree such as an assembly, or
        an attested derivation output) and at up to 8 parents. Refs are named branches updated by
        compare-and-swap, so many agents can share a branch without a coordinator: a stale writer
        is rejected and must rebase. Commit ids are the same K(0x06 | ...) the off-chain
        repository computes, so a history can be mirrored on and off chain byte for byte.
"""

interface Store:
    def exists(id: bytes32) -> bool: view

interface Receipts:
    def output_valid(sid: bytes32) -> bool: view

struct Commit:
    tree: bytes32
    parents_hash: bytes32
    first_parent: bytes32
    n_parents: uint8
    author: address
    time: uint64
    meta: bytes32

struct Ref:
    commit: bytes32
    owner: address

store: public(Store)
receipts: public(Receipts)
commits: public(HashMap[bytes32, Commit])
refs: public(HashMap[bytes32, Ref])
writers: public(HashMap[bytes32, HashMap[address, bool]])

event Committed:
    cid: indexed(bytes32)
    tree: indexed(bytes32)
    author: indexed(address)
    meta: bytes32

event RefUpdated:
    name: indexed(bytes32)
    old: bytes32
    new: bytes32
    by: indexed(address)


@deploy
def __init__(store: address, receipts: address):
    self.store = Store(store)
    self.receipts = Receipts(receipts)


@internal
@view
def _tree_known(tree: bytes32) -> bool:
    if staticcall self.store.exists(tree):
        return True
    if self.receipts.address != empty(address):
        return staticcall self.receipts.output_valid(tree)
    return False


@external
def commit(tree: bytes32, parents: DynArray[bytes32, 8], meta: bytes32) -> bytes32:
    """
    @notice Record a commit. `tree` must be registered (or a valid derivation output); `meta` is
            the keccak of canonical JSON provenance (agent, model, tool, params, prompt hash...).
            id = K(0x06 | tree | n_parents | parents_digest | author | time | meta)
    """
    assert self._tree_known(tree), "unknown tree"
    pd: bytes32 = empty(bytes32)
    for p: bytes32 in parents:
        assert self.commits[p].author != empty(address), "unknown parent"
        pd = keccak256(concat(pd, p))
    first: bytes32 = empty(bytes32)
    if len(parents) > 0:
        first = parents[0]
    t: uint64 = convert(block.timestamp, uint64)
    cid: bytes32 = keccak256(concat(b"\x06", tree, slice(convert(len(parents), bytes32), 31, 1), pd,
                                    convert(msg.sender, bytes20), slice(convert(convert(t, uint256), bytes32), 24, 8), meta))
    if self.commits[cid].author == empty(address):
        self.commits[cid] = Commit(tree=tree, parents_hash=pd, first_parent=first,
                                   n_parents=convert(len(parents), uint8), author=msg.sender, time=t, meta=meta)
        log Committed(cid=cid, tree=tree, author=msg.sender, meta=meta)
    return cid


@external
@view
def is_parent(cid: bytes32, parents: DynArray[bytes32, 8], candidate: bytes32) -> bool:
    """@notice Check a claimed parent list against the stored parents digest."""
    c: Commit = self.commits[cid]
    assert c.author != empty(address), "unknown commit"
    pd: bytes32 = empty(bytes32)
    found: bool = False
    for p: bytes32 in parents:
        pd = keccak256(concat(pd, p))
        if p == candidate:
            found = True
    return pd == c.parents_hash and len(parents) == convert(c.n_parents, uint256) and found


@external
def set_writer(name: String[64], agent: address, allowed: bool):
    key: bytes32 = keccak256(name)
    assert self.refs[key].owner == msg.sender, "not ref owner"
    self.writers[key][agent] = allowed


@external
def update_ref(name: String[64], new: bytes32, expected_old: bytes32):
    """
    @notice Compare-and-swap a branch. The first writer owns the name; owners authorize agents
            with set_writer. Writers may only fast-forward: `new` must have `expected_old` as its
            first parent (merge commits list the branch head first). Owners may also reset.
    """
    key: bytes32 = keccak256(name)
    r: Ref = self.refs[key]
    assert self.commits[new].author != empty(address), "unknown commit"
    if r.owner == empty(address):
        assert expected_old == empty(bytes32), "ref does not exist"
        r.owner = msg.sender
    else:
        assert msg.sender == r.owner or self.writers[key][msg.sender], "not authorized"
        assert r.commit == expected_old, "stale ref"
        assert self.commits[new].first_parent == expected_old or msg.sender == r.owner, "not a fast-forward"
    log RefUpdated(name=key, old=r.commit, new=new, by=msg.sender)
    r.commit = new
    self.refs[key] = r


@external
@view
def ref(name: String[64]) -> bytes32:
    return self.refs[keccak256(name)].commit
