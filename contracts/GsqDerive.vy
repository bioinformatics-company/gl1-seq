# pragma version ~=0.4.3
"""
@title  gl1-seq v3 derivation receipts: direct attestation and optimistic claims
@notice A receipt certifies "output = op(inputs, params)" for inputs held in GsqStore.
        - attest(): the output is materialized in GsqStore; every output leaf is checked against
          op(inputs) on its range. Final at once; cost O(output length).
        - claim(): only (profile, n, top) of the output is posted, with a bond. Until the window
          closes ANY number of challengers may each open their own dispute; each dispute walks one
          root-to-leaf path of the claimed tree (the claimant reveals, that challenger picks a
          child) and ends with a local check: of one node, of one leaf's encoding, or of the
          symbols of that leaf the challenger names as wrong (GsqOps.check_leaf_window), so every
          step costs a bounded amount of gas whatever the delta. A false claim loses every dispute
          an honest challenger opens; a true one wins every dispute (THEORY.md, Theorems 6-7). The
          claim is valid only when its window has closed and every dispute opened on it has ended
          in the claimant's favour; one lost dispute rejects it.
        Claims are keyed by (receipt id, claimant), so nobody can occupy or burn another party's
        claim. The top's level is bounded by the depth any canonical tree of length n can have,
        so a dispute ends within D(n) + 1 reveals and one pointer. Payments are credited and
        withdrawn (pull).
        receipt id = K(0x05 | op | n_inputs | inputs | K(params) | output_id), as off chain.
"""

interface Codec:
    def check_leaf(leaf: Bytes[16389]) -> (uint256, uint256, bool, bool): view
    def check_node(node: Bytes[2563]) -> (uint256, uint256, uint256, bool, bool): view
    def seq_id(profile: uint256, n: uint256, top: bytes32) -> bytes32: view

interface Store:
    def sequences(arg0: bytes32) -> Seq: view
    def leaf_at(sid: bytes32, pos: uint256) -> (bytes32, uint256, Bytes[16389]): view

interface Ops:
    def check_leaf_content(op: uint256, inputs: DynArray[bytes32, 8], params: Bytes[64], profile: uint256,
                           off: uint256, leaf: Bytes[16389]) -> bool: view
    def check_leaf_window(op: uint256, inputs: DynArray[bytes32, 8], params: Bytes[64], profile: uint256,
                          off: uint256, leaf: Bytes[16389], i: uint256, w: uint256) -> bool: view
    def output_length_ok(op: uint256, inputs: DynArray[bytes32, 8], params: Bytes[64], profile: uint256,
                         n: uint256) -> bool: view
    def delta_record_bad(rid: bytes32, base: bytes32, k: uint256) -> bool: view

struct Seq:
    profile: uint8
    n: uint64
    top: bytes32
    registrant: address

struct Game:
    h: bytes32           # the item the claimant must reveal next (or the node just revealed)
    off: uint64
    span: uint64
    level: uint8         # expected level of h; 255 = unknown (the top)
    turn: uint8          # 0 none, 1 claimant reveals, 2 challenger chooses, 3 claimant won,
                         # 4 challenger won, 5 bond refunded after the claim was rejected,
                         # 6 challenger names the symbols of the revealed leaf that are wrong
    deadline: uint64
    bond: uint256

struct Claim:
    claimant: address
    op: uint8
    profile: uint8
    status: uint8        # 0 none, 1 open, 2 valid, 3 rejected
    n: uint64
    deadline: uint64     # end of the challenge window
    top: bytes32
    output: bytes32
    rid: bytes32         # receipt id
    args: bytes32        # K(abi(inputs, params)): binds the inputs passed to later calls
    bond: uint256
    open_games: uint256

OP_APPLY: constant(uint256) = 5
OP_CONVERT: constant(uint256) = 6
MAXLEAF: constant(uint256) = 16389
MAXNODE: constant(uint256) = 2563
UNKNOWN: constant(uint8) = 255
G_MIN: constant(uint256) = 4

codec: public(Codec)
store: public(Store)
ops: public(Ops)
claim_bond: public(uint256)
challenge_bond: public(uint256)
claim_window: public(uint256)
response_window: public(uint256)
claims: public(HashMap[bytes32, Claim])                      # claim id = K(receipt id | claimant)
games: public(HashMap[bytes32, HashMap[address, Game]])      # (claim id, challenger) -> dispute
credit: public(HashMap[address, uint256])                    # withdrawable balances
receipt_valid: public(HashMap[bytes32, bool])
output_valid: public(HashMap[bytes32, bool])

event Claimed:
    cid: indexed(bytes32)
    rid: indexed(bytes32)
    claimant: indexed(address)
    output: bytes32
    op: uint8
    n: uint64

event Challenged:
    cid: indexed(bytes32)
    challenger: indexed(address)

event Revealed:
    cid: indexed(bytes32)
    challenger: indexed(address)
    level: uint256
    off: uint256
    span: uint256

event Resolved:
    cid: indexed(bytes32)
    challenger: indexed(address)
    claimant_won: bool
    reason: String[48]

event Rejected:
    cid: indexed(bytes32)
    reason: String[48]

event Valid:
    rid: indexed(bytes32)
    output: indexed(bytes32)
    how: String[8]


@deploy
def __init__(codec: address, store: address, ops: address, claim_bond: uint256, challenge_bond: uint256,
             claim_window: uint256, response_window: uint256):
    self.codec = Codec(codec)
    self.store = Store(store)
    self.ops = Ops(ops)
    self.claim_bond = claim_bond
    self.challenge_bond = challenge_bond
    self.claim_window = claim_window
    self.response_window = response_window


@internal
@pure
def _family(profile: uint256) -> uint256:
    if profile == 1 or profile == 2:
        return 1
    if profile == 3:
        return 2
    return 3


@internal
@pure
def _max_depth(n: uint256, profile: uint256) -> uint256:
    """
    @notice Deepest canonical tree of n symbols: every leaf but the last holds >= L_min symbols and
            every group but the last >= G_MIN items, so level sizes are at most
            m_0 = (n - 1) // L_min + 1 and m_(j+1) = (m_j - 1) // G_MIN + 1 (THEORY.md, Theorem 4).
    """
    if n <= 1:
        return 0
    lmin: uint256 = 1024
    if profile == 3:
        lmin = 2048
    m: uint256 = (n - 1) // lmin + 1
    d: uint256 = 0
    for _i: uint256 in range(64):
        if m <= 1:
            break
        m = (m - 1) // G_MIN + 1
        d += 1
    return d


@internal
@view
def _receipt_id(op: uint256, inputs: DynArray[bytes32, 8], params: Bytes[64], output: bytes32) -> bytes32:
    enc: Bytes[320] = abi_encode(inputs)          # offset | length | elements
    ins: Bytes[320] = slice(enc, 64, 32 * len(inputs))
    return keccak256(concat(b"\x05", slice(convert(op, bytes32), 31, 1), slice(convert(len(inputs), bytes32), 31, 1),
                            ins, keccak256(params), output))


@external
@pure
def claim_id(rid: bytes32, claimant: address) -> bytes32:
    return keccak256(concat(rid, convert(claimant, bytes20)))


@internal
def _valid(rid: bytes32, output: bytes32, how: String[8]):
    self.receipt_valid[rid] = True
    self.output_valid[output] = True
    log Valid(rid=rid, output=output, how=how)


# ----------------------------------------------------------------------------- direct attestation
@external
def attest(op: uint256, inputs: DynArray[bytes32, 8], params: Bytes[64], out_sid: bytes32) -> bytes32:
    """
    @notice Verify a materialized output completely (its tree was verified when it was stored).
    """
    s: Seq = staticcall self.store.sequences(out_sid)
    assert s.top != empty(bytes32), "output not registered"
    prof: uint256 = convert(s.profile, uint256)
    n: uint256 = convert(s.n, uint256)
    assert staticcall self.ops.output_length_ok(op, inputs, params, prof, n), "length or parameters"
    pos: uint256 = 0
    for _l: uint256 in range(1 << 20):
        if pos >= n:
            break
        h: bytes32 = empty(bytes32)
        off: uint256 = 0
        leaf: Bytes[MAXLEAF] = b""
        h, off, leaf = staticcall self.store.leaf_at(out_sid, pos)
        assert staticcall self.ops.check_leaf_content(op, inputs, params, prof, off, leaf), "content differs"
        pos = off + (extract32(concat(leaf, empty(bytes32)), 1, output_type=uint256) >> 224)
    rid: bytes32 = self._receipt_id(op, inputs, params, out_sid)
    self._valid(rid, out_sid, "attest")
    return rid


# ----------------------------------------------------------------------------- optimistic claims
@external
@payable
def claim(op: uint256, inputs: DynArray[bytes32, 8], params: Bytes[64], profile: uint256, n: uint256,
          top: bytes32) -> bytes32:
    """@return the claim id K(receipt id | msg.sender)"""
    assert staticcall self.ops.output_length_ok(op, inputs, params, profile, n), "length or parameters"
    output: bytes32 = staticcall self.codec.seq_id(profile, n, top)
    rid: bytes32 = self._receipt_id(op, inputs, params, output)
    cid: bytes32 = keccak256(concat(rid, convert(msg.sender, bytes20)))
    assert self.claims[cid].status == 0, "already claimed by this sender"
    assert not self.receipt_valid[rid], "receipt already valid"
    if op == OP_CONVERT:
        # same codes, same family: the output tree is the input tree
        assert top == (staticcall self.store.sequences(inputs[0])).top, "convert keeps the tree"
        self.claims[cid] = Claim(claimant=msg.sender, op=convert(op, uint8), profile=convert(profile, uint8),
                                 status=2, n=convert(n, uint64), deadline=convert(block.timestamp, uint64), top=top,
                                 output=output, rid=rid, args=keccak256(abi_encode(inputs, params)), bond=0,
                                 open_games=0)
        self._valid(rid, output, "convert")
        if msg.value > 0:
            self.credit[msg.sender] += msg.value
        return cid
    assert msg.value >= self.claim_bond, "bond"
    self.claims[cid] = Claim(claimant=msg.sender, op=convert(op, uint8), profile=convert(profile, uint8), status=1,
                             n=convert(n, uint64), deadline=convert(block.timestamp + self.claim_window, uint64),
                             top=top, output=output, rid=rid, args=keccak256(abi_encode(inputs, params)),
                             bond=msg.value, open_games=0)
    log Claimed(cid=cid, rid=rid, claimant=msg.sender, output=output, op=convert(op, uint8), n=convert(n, uint64))
    return cid


@external
@payable
def challenge(cid: bytes32):
    """@notice Open a dispute of your own; any number of challengers may do so in the window."""
    c: Claim = self.claims[cid]
    assert c.status == 1 and block.timestamp < convert(c.deadline, uint256), "not open"
    assert msg.sender != c.claimant, "claimant cannot challenge itself"
    assert self.games[cid][msg.sender].turn == 0, "already challenged"
    assert msg.value >= self.challenge_bond, "bond"
    self.games[cid][msg.sender] = Game(h=c.top, off=0, span=c.n, level=UNKNOWN, turn=1,
                                       deadline=convert(block.timestamp + self.response_window, uint64),
                                       bond=msg.value)
    c.open_games += 1
    self.claims[cid] = c
    log Challenged(cid=cid, challenger=msg.sender)


@internal
def _claimant_won(cid: bytes32, challenger: address, reason: String[48]):
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][challenger]
    g.turn = 3
    self.credit[c.claimant] += g.bond          # the losing challenger's bond
    g.bond = 0
    self.games[cid][challenger] = g
    c.open_games -= 1
    self.claims[cid] = c
    log Resolved(cid=cid, challenger=challenger, claimant_won=True, reason=reason)


@internal
def _challenger_won(cid: bytes32, challenger: address, reason: String[48]):
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][challenger]
    g.turn = 4
    self.credit[challenger] += g.bond + c.bond  # own bond back + the claimant's bond
    g.bond = 0
    c.bond = 0
    c.status = 3
    c.open_games -= 1
    self.games[cid][challenger] = g
    self.claims[cid] = c
    log Resolved(cid=cid, challenger=challenger, claimant_won=False, reason=reason)
    log Rejected(cid=cid, reason=reason)


@external
def reveal_node(cid: bytes32, challenger: address, node: Bytes[MAXNODE]):
    """@notice Anyone may reveal on the claimant's behalf: the data, not the sender, decides."""
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][challenger]
    assert c.status == 1 and g.turn == 1, "not the claimant's turn"
    assert keccak256(node) == g.h, "not the challenged item"
    level: uint256 = 0
    m: uint256 = 0
    total: uint256 = 0
    vl: bool = False
    vn: bool = False
    level, m, total, vl, vn = staticcall self.codec.check_node(node)     # reverts on a malformed node
    log Revealed(cid=cid, challenger=challenger, level=level, off=convert(g.off, uint256), span=convert(g.span, uint256))
    is_last: bool = g.off + g.span == c.n                                 # spans are >= 1, so: rightmost
    if total != convert(g.span, uint256):
        self._challenger_won(cid, challenger, "children lengths do not add up")
        return
    if g.level != UNKNOWN and level != convert(g.level, uint256):
        self._challenger_won(cid, challenger, "node at the wrong level")
        return
    if g.level == UNKNOWN and (m < 2 or level > self._max_depth(convert(c.n, uint256), convert(c.profile, uint256))):
        self._challenger_won(cid, challenger, "top: one child, or deeper than any tree")
        return
    if not (vl if is_last else vn):
        self._challenger_won(cid, challenger, "grouping rule violated")
        return
    g.level = convert(level, uint8)
    g.turn = 2
    g.deadline = convert(block.timestamp + self.response_window, uint64)
    self.games[cid][challenger] = g


@external
def choose(cid: bytes32, node: Bytes[MAXNODE], j: uint256):
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][msg.sender]
    assert c.status == 1 and g.turn == 2, "not your turn"
    assert keccak256(node) == g.h, "not the revealed node"
    m: uint256 = convert(slice(node, 2, 1), uint256)
    assert j < m, "child index"
    off: uint256 = convert(g.off, uint256)
    for i: uint256 in range(64):
        if i >= j:
            break
        off += extract32(node, 3 + 40 * i, output_type=uint256) >> 192
    g.h = extract32(node, 11 + 40 * j)
    g.off = convert(off, uint64)
    g.span = convert(extract32(node, 3 + 40 * j, output_type=uint256) >> 192, uint64)
    g.level = g.level - 1
    g.turn = 1
    g.deadline = convert(block.timestamp + self.response_window, uint64)
    self.games[cid][msg.sender] = g


@external
def reveal_leaf(cid: bytes32, challenger: address, leaf: Bytes[MAXLEAF], inputs: DynArray[bytes32, 8],
                params: Bytes[64]):
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][challenger]
    assert c.status == 1 and g.turn == 1, "not the claimant's turn"
    assert keccak256(concat(b"\x00", leaf)) == g.h, "not the challenged item"
    assert keccak256(abi_encode(inputs, params)) == c.args, "inputs or params differ from the claim"
    if g.level != 0 and g.level != UNKNOWN:
        self._challenger_won(cid, challenger, "leaf at an internal level")
        return
    fam: uint256 = 0
    L: uint256 = 0
    vl: bool = False
    vn: bool = False
    fam, L, vl, vn = staticcall self.codec.check_leaf(leaf)
    log Revealed(cid=cid, challenger=challenger, level=0, off=convert(g.off, uint256), span=convert(g.span, uint256))
    if fam != self._family(convert(c.profile, uint256)) or L != convert(g.span, uint256):
        self._challenger_won(cid, challenger, "leaf family or length mismatch")
        return
    if not (vl if g.off + g.span == c.n else vn):
        self._challenger_won(cid, challenger, "segmentation rule violated")
        return
    # a well-formed leaf: its content is disputed symbol by symbol. The challenger, who knows
    # op(inputs), names symbols that differ (point); naming none in time concedes the dispute.
    g.level = 0
    g.turn = 6
    g.deadline = convert(block.timestamp + self.response_window, uint64)
    self.games[cid][challenger] = g


@external
def point(cid: bytes32, leaf: Bytes[MAXLEAF], inputs: DynArray[bytes32, 8], params: Bytes[64], i: uint256,
          w: uint256):
    """
    @notice The challenger names symbols [i, i + w) of the revealed leaf as different from
            op(inputs). Only those symbols are evaluated: one symbol costs a bounded amount of gas
            for every op (for APPLY, a binary search over the delta's records and one read).
    """
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][msg.sender]
    assert c.status == 1 and g.turn == 6, "not your turn to point"
    assert keccak256(concat(b"\x00", leaf)) == g.h, "not the revealed leaf"
    assert keccak256(abi_encode(inputs, params)) == c.args, "inputs or params differ from the claim"
    if staticcall self.ops.check_leaf_window(convert(c.op, uint256), inputs, params, convert(c.profile, uint256),
                                             convert(g.off, uint256), leaf, i, w):
        self._claimant_won(cid, msg.sender, "the named symbols are correct")
    else:
        self._challenger_won(cid, msg.sender, "leaf content differs from op(inputs)")


@external
def timeout(cid: bytes32, challenger: address):
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][challenger]
    assert c.status == 1 and (g.turn == 1 or g.turn == 2 or g.turn == 6) and \
        block.timestamp > convert(g.deadline, uint256), "no timeout"
    if g.turn == 1:
        self._challenger_won(cid, challenger, "claimant did not reveal in time")
    else:
        self._claimant_won(cid, challenger, "challenger did not move in time")


@external
def refund(cid: bytes32):
    """@notice After a claim is rejected, a challenger whose dispute was still running gets its bond back."""
    c: Claim = self.claims[cid]
    g: Game = self.games[cid][msg.sender]
    assert c.status == 3 and (g.turn == 1 or g.turn == 2 or g.turn == 6), "nothing to refund"
    self.credit[msg.sender] += g.bond
    g.bond = 0
    g.turn = 5
    self.games[cid][msg.sender] = g


@external
def reject_bad_delta(cid: bytes32, inputs: DynArray[bytes32, 8], params: Bytes[64], k: uint256):
    """@notice O(1) fraud proof against an APPLY claim whose delta is invalid at record k."""
    c: Claim = self.claims[cid]
    assert c.status == 1 and convert(c.op, uint256) == OP_APPLY, "not an open APPLY claim"
    assert keccak256(abi_encode(inputs, params)) == c.args, "inputs or params differ from the claim"
    assert staticcall self.ops.delta_record_bad(extract32(params, 0), inputs[0], k), "delta is fine there"
    self.credit[msg.sender] += c.bond
    c.bond = 0
    c.status = 3
    self.claims[cid] = c
    log Rejected(cid=cid, reason="delta is not valid")


@external
def finalize(cid: bytes32):
    c: Claim = self.claims[cid]
    assert c.status == 1 and c.open_games == 0, "not finalizable"
    assert block.timestamp >= convert(c.deadline, uint256), "challenge window open"
    c.status = 2
    self.credit[c.claimant] += c.bond
    c.bond = 0
    self.claims[cid] = c
    self._valid(c.rid, c.output, "claim")


@external
@nonreentrant
def withdraw() -> uint256:
    amount: uint256 = self.credit[msg.sender]
    self.credit[msg.sender] = 0
    if amount > 0:
        raw_call(msg.sender, b"", value=amount)
    return amount
