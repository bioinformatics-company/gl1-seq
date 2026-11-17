// SPDX-License-Identifier: MIT
pragma solidity 0.8.28;

/// @title  GsqCommitments: salted commitments to private genomic data, in batches
/// @notice An institution (a biobank, a sequencing centre, a hospital laboratory) keeps its genomes,
///         reads, alignments and calls in its own protected environment. What it records here is a
///         commitment to each object's record, salted so that it reveals nothing:
///
///             leaf = keccak256("gl1seq-commit/1" | salt | keccak256(record))
///
///         where the salt is 32 random bytes the institution keeps beside the object and the record
///         is the canonical JSON that describes the object (its digests, the public reference it was
///         made against, how it was made; `pilot/commitments.py`). Leaves are committed by the root
///         of an RFC 9162 Merkle tree over them (keccak256, 0x00 before a leaf, 0x01 before a pair
///         of nodes), one transaction per batch of any size.
///
///         Later the institution shows a party the record, the salt and the leaf's audit path, and
///         the party checks with `verify` that the leaf was committed in that batch, by that
///         institution, at that time, and is neither withdrawn nor in a revoked batch. Destroying
///         the salt unlinks: nobody, the institution included, can then tie the commitment to the
///         data, which serves erasure. A batch names the public objects it rests on (a reference
///         genome's id, an update's certificate, the engine and the semantics a step ran under) and
///         the batches it derives from, so that a provenance chain (original analysis, certified
///         reference change, updated result) is public in its shape and private in its content.
///
///         No personal data belongs here: records, participants' names and sample codes stay off
///         chain, because chain state cannot be erased. Anyone may register an institution; the
///         registry's curators mark the ones whose identity they checked (`verified`). An
///         institution's owner appoints operators (keys for automated pipelines) and can hand the
///         institution on in two steps. Commitments are append-only: a batch can be revoked and a
///         leaf withdrawn, never changed or removed.
contract GsqCommitments {
    uint8 public constant ACTIVE = 0;
    uint8 public constant REVOKED = 1;
    uint256 public constant MAX_LINKS = 32;      // public references, and parent batches, per batch
    uint256 public constant MAX_PATH = 64;       // audit path length (trees of up to 2^64 leaves)
    bytes15 public constant LEAF_TAG = "gl1seq-commit/1";

    struct Institution {
        address owner;
        address pendingOwner;
        uint64 created;
        bool verified;
        string name;            // public name (no personal data)
        string meta;            // canonical JSON: contact, jurisdiction, policy
    }

    struct Batch {
        bytes32 root;           // RFC 9162 tree head over the leaves
        uint64 institution;
        uint64 size;            // leaves
        uint64 time;            // block time of the commitment
        uint8 status;
        bytes32 schema;         // keccak256 of the record schema's name, e.g. "gl1seq/alignment/1"
        bytes32 linksHash;      // keccak256(abi.encode(refs, parents))
        bytes32 reason;         // why it was revoked (0 while active)
    }

    address public owner;
    mapping(address => bool) public isCurator;
    uint64 public institutionCount;
    uint64 public batchCount;
    mapping(uint64 => Institution) private institutions;
    mapping(uint64 => mapping(address => bool)) public isOperator;
    mapping(uint64 => Batch) private batches;
    mapping(bytes32 => uint64) public batchOfRoot;
    mapping(uint64 => mapping(bytes32 => bool)) public withdrawn;
    mapping(uint64 => mapping(address => bytes32)) public attestation;

    event OwnerSet(address indexed owner);
    event CuratorSet(address indexed curator, bool enabled);
    event InstitutionRegistered(uint64 indexed id, address indexed owner, string name, string meta);
    event InstitutionMeta(uint64 indexed id, string meta);
    event InstitutionVerified(uint64 indexed id, bool verified, address indexed curator);
    event OperatorSet(uint64 indexed id, address indexed operator, bool enabled);
    event TransferStarted(uint64 indexed id, address indexed from, address indexed to);
    event Transferred(uint64 indexed id, address indexed from, address indexed to);
    event BatchCommitted(uint64 indexed batch, uint64 indexed institution, bytes32 indexed root, uint64 size, bytes32 schema,
                         bytes32[] refs, uint64[] parents, address committer);
    event BatchRevoked(uint64 indexed batch, bytes32 reason, address by);
    event LeafWithdrawn(uint64 indexed batch, bytes32 indexed leaf, address by);
    event Attested(uint64 indexed batch, address indexed attester, bytes32 statement);

    error NotOwner();
    error NotCurator();
    error NotInstitutionOwner();
    error NotAuthorized();
    error NotPendingOwner();
    error UnknownInstitution();
    error UnknownBatch();
    error EmptyRoot();
    error EmptyBatch();
    error RootCommitted(uint64 batch);
    error TooManyLinks();
    error AlreadyRevoked();
    error EmptyName();

    constructor(address owner_) {
        owner = owner_;
        emit OwnerSet(owner_);
    }

    // ------------------------------------------------------------------ the registry's roles
    modifier onlyOwner() {
        if (msg.sender != owner) revert NotOwner();
        _;
    }

    function setOwner(address next) external onlyOwner {
        owner = next;
        emit OwnerSet(next);
    }

    function setCurator(address who, bool enabled) external onlyOwner {
        isCurator[who] = enabled;
        emit CuratorSet(who, enabled);
    }

    // ------------------------------------------------------------------ institutions
    function _inst(uint64 id) private view returns (Institution storage s) {
        s = institutions[id];
        if (s.owner == address(0)) revert UnknownInstitution();
    }

    function _mayWrite(uint64 id) private view {
        Institution storage s = _inst(id);
        if (msg.sender != s.owner && !isOperator[id][msg.sender]) revert NotAuthorized();
    }

    /// @notice A new institution owned by the caller. Its name is public and need not be unique;
    ///         a curator's `verified` mark is what says who it is.
    function registerInstitution(string calldata name, string calldata meta) external returns (uint64 id) {
        if (bytes(name).length == 0) revert EmptyName();
        id = ++institutionCount;
        institutions[id] = Institution({owner: msg.sender, pendingOwner: address(0), created: uint64(block.timestamp), verified: false,
                                        name: name, meta: meta});
        emit InstitutionRegistered(id, msg.sender, name, meta);
    }

    function setMeta(uint64 id, string calldata meta) external {
        Institution storage s = _inst(id);
        if (msg.sender != s.owner) revert NotInstitutionOwner();
        s.meta = meta;
        emit InstitutionMeta(id, meta);
    }

    function setOperator(uint64 id, address operator, bool enabled) external {
        Institution storage s = _inst(id);
        if (msg.sender != s.owner) revert NotInstitutionOwner();
        isOperator[id][operator] = enabled;
        emit OperatorSet(id, operator, enabled);
    }

    /// @notice Hand the institution to `to`, who takes it with `acceptInstitution` (a mistyped
    ///         address cannot take it). Operators stay until the new owner removes them.
    function transferInstitution(uint64 id, address to) external {
        Institution storage s = _inst(id);
        if (msg.sender != s.owner) revert NotInstitutionOwner();
        s.pendingOwner = to;
        emit TransferStarted(id, msg.sender, to);
    }

    function acceptInstitution(uint64 id) external {
        Institution storage s = _inst(id);
        if (msg.sender != s.pendingOwner || msg.sender == address(0)) revert NotPendingOwner();
        address from = s.owner;
        s.owner = msg.sender;
        s.pendingOwner = address(0);
        emit Transferred(id, from, msg.sender);
    }

    function setVerified(uint64 id, bool verified) external {
        if (!isCurator[msg.sender]) revert NotCurator();
        _inst(id).verified = verified;
        emit InstitutionVerified(id, verified, msg.sender);
    }

    function institution(uint64 id) external view returns (Institution memory) {
        return _inst(id);
    }

    // ------------------------------------------------------------------ batches
    /// @notice Commit a batch: the root of the tree over `size` leaves, the schema their records
    ///         follow, the public objects the batch rests on (`refs`: ids of reference genomes,
    ///         certificates, engine and semantics names, each as 32 bytes) and the batches it
    ///         derives from (`parents`, any institution's). A root is committed once, registry-wide.
    function commit(uint64 id, bytes32 root, uint64 size, bytes32 schema, bytes32[] calldata refs, uint64[] calldata parents)
        external returns (uint64 batch)
    {
        _mayWrite(id);
        if (root == bytes32(0)) revert EmptyRoot();
        if (size == 0) revert EmptyBatch();
        if (refs.length > MAX_LINKS || parents.length > MAX_LINKS) revert TooManyLinks();
        uint64 prev = batchOfRoot[root];
        if (prev != 0) revert RootCommitted(prev);
        uint64 n = batchCount;
        for (uint256 i = 0; i < parents.length; i++) {
            if (parents[i] == 0 || parents[i] > n) revert UnknownBatch();
        }
        batch = n + 1;
        batchCount = batch;
        batches[batch] = Batch({root: root, institution: id, size: size, time: uint64(block.timestamp), status: ACTIVE, schema: schema,
                                linksHash: keccak256(abi.encode(refs, parents)), reason: bytes32(0)});
        batchOfRoot[root] = batch;
        emit BatchCommitted(batch, id, root, size, schema, refs, parents, msg.sender);
    }

    function _batch(uint64 b) private view returns (Batch storage s) {
        s = batches[b];
        if (s.root == bytes32(0)) revert UnknownBatch();
    }

    /// @notice Revoke a batch (its records were wrong, or its data are gone); permanent.
    function revoke(uint64 b, bytes32 reason) external {
        Batch storage s = _batch(b);
        _mayWrite(s.institution);
        if (s.status == REVOKED) revert AlreadyRevoked();
        s.status = REVOKED;
        s.reason = reason;
        emit BatchRevoked(b, reason, msg.sender);
    }

    /// @notice Withdraw leaves of a batch (consent withdrawn, data erased): `verify` no longer calls
    ///         them current. A withdrawn leaf names nothing without its salt.
    function withdraw(uint64 b, bytes32[] calldata leaves) external {
        Batch storage s = _batch(b);
        _mayWrite(s.institution);
        for (uint256 i = 0; i < leaves.length; i++) {
            if (!withdrawn[b][leaves[i]]) {
                withdrawn[b][leaves[i]] = true;
                emit LeafWithdrawn(b, leaves[i], msg.sender);
            }
        }
    }

    /// @notice A statement about a batch by anyone (an auditor, a sequencing centre, a regulator):
    ///         32 bytes, typically the hash of a report the attester publishes. The latest per
    ///         attester is kept; every one is in the events.
    function attest(uint64 b, bytes32 statement) external {
        _batch(b);
        attestation[b][msg.sender] = statement;
        emit Attested(b, msg.sender, statement);
    }

    function batchInfo(uint64 b) external view returns (Batch memory) {
        return _batch(b);
    }

    /// @notice Whether `refs` and `parents` are the links batch `b` was committed with.
    function linksOf(uint64 b, bytes32[] calldata refs, uint64[] calldata parents) external view returns (bool) {
        return _batch(b).linksHash == keccak256(abi.encode(refs, parents));
    }

    // ------------------------------------------------------------------ verification
    /// @notice The leaf of a record: the hash of the tag, the salt and the record's hash.
    function leafOf(bytes32 salt, bytes32 recordHash) public pure returns (bytes32) {
        return keccak256(abi.encodePacked(LEAF_TAG, salt, recordHash));
    }

    /// @notice RFC 9162 §2.1.3.2: whether `leaf` is leaf `index` of the tree whose head is `root`
    ///         over `size` leaves, given its audit path.
    function inclusion(bytes32 root, uint64 size, bytes32 leaf, uint64 index, bytes32[] calldata path) public pure returns (bool) {
        if (index >= size || path.length > MAX_PATH) return false;
        uint64 fn = index;
        uint64 sn = size - 1;
        bytes32 r = keccak256(abi.encodePacked(bytes1(0x00), leaf));
        for (uint256 i = 0; i < path.length; i++) {
            if (sn == 0) return false;
            if (fn & 1 == 1 || fn == sn) {
                r = keccak256(abi.encodePacked(bytes1(0x01), path[i], r));
                if (fn & 1 == 0) {
                    while (fn & 1 == 0 && fn != 0) {
                        fn >>= 1;
                        sn >>= 1;
                    }
                }
            } else {
                r = keccak256(abi.encodePacked(bytes1(0x01), r, path[i]));
            }
            fn >>= 1;
            sn >>= 1;
        }
        return sn == 0 && r == root;
    }

    /// @notice Check a commitment: `included` when `leaf` is leaf `index` of batch `b`; `current`
    ///         when, in addition, the batch is not revoked and the leaf not withdrawn.
    function verify(uint64 b, bytes32 leaf, uint64 index, bytes32[] calldata path)
        external view returns (bool included, bool current, uint64 institutionId, uint64 time)
    {
        Batch storage s = batches[b];
        if (s.root == bytes32(0)) return (false, false, 0, 0);
        included = inclusion(s.root, s.size, leaf, index, path);
        current = included && s.status == ACTIVE && !withdrawn[b][leaf];
        return (included, current, s.institution, s.time);
    }
}
