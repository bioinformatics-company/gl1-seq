// SPDX-License-Identifier: MIT
pragma solidity 0.8.28;

/// @title  GenomeStore: gl1-seq v3 objects of whole genomes, content-addressed in chain state
/// @notice Holds the leaves, record pages and internal nodes of gl1-seq v3 trees (SPEC.md §3, §5,
///         §7). Each object is the code of a data contract behind the 12-byte loader of SPEC §12
///         (`0x61 | u16(n) | 0x80600c6000396000f3 | bytes`), deployed by CREATE2 with the object's
///         id as salt, so its address is a function of this contract and the object alone.
///
///         What a write guarantees:
///         - the id is computed here from the bytes (`K(0x00 | leaf)`, `K(0x00 | page)`, `K(node)`):
///           a stored object is always the preimage of its id;
///         - a leaf's or page's framing is consistent (codec tag, length field and byte count; page
///           record lengths), so the length recorded for it is the one its bytes declare;
///         - a node is stored only after all its children, one level below, of one family, each with
///           the length the node records for it: every stored object heads a complete tree, present
///           in chain state, whose length is known.
///         What it does not check is canonical form (content-defined cuts, grouping), which costs
///         about 230 gas per symbol in GsqStore's verify-on-write; every reader checks it on what it
///         reads (the genome browser decodes every object strictly and recomputes ids), and a tree
///         that needs on-chain canonicality (certified receipts) is put into GsqStore as well.
contract GenomeStore {
    uint8 public constant FAM_NUC = 1;
    uint8 public constant FAM_AA = 2;
    uint8 public constant FAM_BYTE = 3;
    uint8 public constant FAM_REC = 16;
    uint256 private constant MAX_LEAF = 16389;   // B8 leaf of 16,384 symbols
    uint256 private constant MAX_PAGE = 12418;   // 3 + 64 x 2 + (8,191 + 4,096) record bytes
    uint256 private constant MAX_NODE = 2563;    // 3 + 64 x 40

    // object word: data contract (bits 0-159) | length (160-223: symbols or records under the
    // object) | level (224-231: 0 for leaves and pages) | family (232-239: 1 nuc, 2 aa, 3 byte,
    // 16 records). Zero when the object is not stored.
    mapping(bytes32 => uint256) private obj;
    uint256 public objectCount;
    uint256 public storedBytes;

    event Stored(bytes32 indexed id, uint8 level, uint8 family, uint64 length, uint32 size);

    error BadLeaf(uint256 index);
    error BadPage(uint256 index);
    error BadNode(uint256 index, uint256 child);
    error NotStored(bytes32 id);
    error WrongFamily(bytes32 id);
    error CreateFailed(bytes32 id);

    // ------------------------------------------------------------------------------- writes

    /// @notice Stores sequence leaves (any order). Returns how many were new.
    function putLeaves(bytes[] calldata leaves) external returns (uint256 added) {
        uint256 bytesAdded;
        for (uint256 i; i < leaves.length; ++i) {
            bytes calldata x = leaves[i];
            (uint256 len, uint8 fam, bool ok) = _leafFrame(x);
            if (!ok) revert BadLeaf(i);
            bytes32 id = _hashTagged(x);
            if (obj[id] != 0) continue;
            _record(id, _deploy(id, x), len, 0, fam, x.length);
            ++added;
            bytesAdded += x.length;
        }
        _count(added, bytesAdded);
    }

    /// @notice Stores record pages (any order). Returns how many were new.
    function putPages(bytes[] calldata pages) external returns (uint256 added) {
        uint256 bytesAdded;
        for (uint256 i; i < pages.length; ++i) {
            bytes calldata x = pages[i];
            (uint256 count, bool ok) = _pageFrame(x);
            if (!ok) revert BadPage(i);
            bytes32 id = _hashTagged(x);
            if (obj[id] != 0) continue;
            _record(id, _deploy(id, x), count, 0, FAM_REC, x.length);
            ++added;
            bytesAdded += x.length;
        }
        _count(added, bytesAdded);
    }

    /// @notice Stores internal nodes, children first (a call may hold several levels, bottom-up).
    ///         Each child must be stored one level below with the node's recorded length (>= 1), and
    ///         all children of a node must be of one family. Returns how many were new.
    function putNodes(bytes[] calldata nodes) external returns (uint256 added) {
        uint256 bytesAdded;
        for (uint256 i; i < nodes.length; ++i) {
            bytes calldata x = nodes[i];
            uint256 n = x.length;
            if (n < 43 || n > MAX_NODE || uint8(x[0]) != 0x01) revert BadNode(i, type(uint256).max);
            uint256 level = uint8(x[1]);
            uint256 m = uint8(x[2]);
            if (level == 0 || m == 0 || m > 64 || n != 3 + 40 * m) revert BadNode(i, type(uint256).max);
            bytes32 id = keccak256(x);
            if (obj[id] != 0) continue;
            uint256 total;
            uint256 fam;
            for (uint256 j; j < m; ++j) {
                uint256 o = 3 + 40 * j;
                uint256 len = uint64(bytes8(x[o:o + 8]));
                uint256 w = obj[bytes32(x[o + 8:o + 40])];
                if (w == 0 || len == 0 || uint64(w >> 160) != len || uint256(uint8(w >> 224)) + 1 != level) revert BadNode(i, j);
                uint256 f = uint8(w >> 232);
                if (j == 0) fam = f;
                else if (f != fam) revert BadNode(i, j);
                total += len;
            }
            if (total > type(uint64).max) revert BadNode(i, type(uint256).max);
            _record(id, _deploy(id, x), total, level, uint8(fam), n);
            ++added;
            bytesAdded += n;
        }
        _count(added, bytesAdded);
    }

    // ------------------------------------------------------------------------------- reads

    /// @notice The data contract, length, level and family of an object (all zero when absent).
    function info(bytes32 id) external view returns (address addr, uint64 length, uint8 level, uint8 family) {
        uint256 w = obj[id];
        return (address(uint160(w)), uint64(w >> 160), uint8(w >> 224), uint8(w >> 232));
    }

    function has(bytes32 id) external view returns (bool) {
        return obj[id] != 0;
    }

    /// @notice The bytes of an object (empty when absent).
    function get(bytes32 id) public view returns (bytes memory out) {
        uint256 w = obj[id];
        if (w == 0) return out;
        address a = address(uint160(w));
        assembly ("memory-safe") {
            let size := sub(extcodesize(a), 12)
            out := mload(0x40)
            mstore(out, size)
            extcodecopy(a, add(out, 32), 12, size)
            mstore(0x40, add(add(out, 32), and(add(size, 31), not(31))))
        }
    }

    /// @notice The bytes of many objects in one call (empty bytes for an absent one): a browser
    ///         reads a level of a tree, or the leaves of a window, in one eth_call.
    function getMany(bytes32[] calldata ids) external view returns (bytes[] memory out) {
        out = new bytes[](ids.length);
        for (uint256 i; i < ids.length; ++i) out[i] = get(ids[i]);
    }

    /// @notice The words of many objects (data contract | length | level | family, as stored).
    function infoMany(bytes32[] calldata ids) external view returns (uint256[] memory out) {
        out = new uint256[](ids.length);
        for (uint256 i; i < ids.length; ++i) out[i] = obj[ids[i]];
    }

    /// @notice The sequence id of a stored tree (SPEC §5): K(0x02 | profile | 0x03 | n:u64 | top).
    function seqId(uint8 profile, bytes32 top) external view returns (bytes32) {
        uint256 w = obj[top];
        if (w == 0) revert NotStored(top);
        if (uint8(w >> 232) != familyOf(profile)) revert WrongFamily(top);
        return keccak256(abi.encodePacked(uint8(0x02), profile, uint8(0x03), uint64(w >> 160), top));
    }

    /// @notice The record-tree id of a stored record tree (SPEC §7): K(0x03 | kind | 0x03 | count:u64 | top).
    function rtreeId(uint8 kind, bytes32 top) external view returns (bytes32) {
        uint256 w = obj[top];
        if (w == 0) revert NotStored(top);
        if (uint8(w >> 232) != FAM_REC) revert WrongFamily(top);
        return keccak256(abi.encodePacked(uint8(0x03), kind, uint8(0x03), uint64(w >> 160), top));
    }

    /// @notice The family of a profile (SPEC §2): DNA and RNA nuc, protein aa, text byte; 0 otherwise.
    function familyOf(uint8 profile) public pure returns (uint8) {
        if (profile == 1 || profile == 2) return FAM_NUC;
        if (profile == 3) return FAM_AA;
        if (profile == 4) return FAM_BYTE;
        return 0;
    }

    // ------------------------------------------------------------------------------- internals

    /// Framing of a leaf (SPEC §3): codec tag, length field and byte count agree, length within the
    /// family's Lmax. Returns (length, family, ok).
    function _leafFrame(bytes calldata x) private pure returns (uint256 len, uint8 fam, bool ok) {
        uint256 n = x.length;
        if (n < 5 || n > MAX_LEAF) return (0, 0, false);
        uint256 tag = uint8(x[0]);
        len = uint32(bytes4(x[1:5]));
        if (tag == 1) {
            if (n < 7) return (0, 0, false);
            uint256 r = uint16(bytes2(x[5:7]));
            return (len, FAM_NUC, len <= 16384 && n == 7 + (len + 3) / 4 + 5 * r);
        }
        if (tag == 2) return (len, FAM_NUC, len <= 16384 && n == 5 + (len + 1) / 2);
        if (tag == 3) return (len, FAM_AA, len <= 8192 && n == 5 + (5 * len + 7) / 8);
        if (tag == 4) return (len, FAM_BYTE, len <= 16384 && n == 5 + len);
        return (0, 0, false);
    }

    /// Framing of a page (SPEC §7): 0x10 | count:u16 | count x (len:u16 | record), at most 64
    /// records of at most 4,096 bytes that end exactly at the end. Returns (count, ok).
    function _pageFrame(bytes calldata x) private pure returns (uint256 count, bool ok) {
        uint256 n = x.length;
        if (n < 3 || n > MAX_PAGE || uint8(x[0]) != 0x10) return (0, false);
        count = uint16(bytes2(x[1:3]));
        if (count > 64) return (0, false);
        uint256 o = 3;
        for (uint256 j; j < count; ++j) {
            if (o + 2 > n) return (0, false);
            uint256 len = uint16(bytes2(x[o:o + 2]));
            if (len > 4096) return (0, false);
            o += 2 + len;
        }
        return (count, o == n);
    }

    /// K(0x00 | x): the id of a leaf or a page.
    function _hashTagged(bytes calldata x) private pure returns (bytes32 h) {
        assembly ("memory-safe") {
            let p := mload(0x40)
            mstore8(p, 0)
            calldatacopy(add(p, 1), x.offset, x.length)
            h := keccak256(p, add(x.length, 1))
        }
    }

    /// The init code of a data contract: a loader that returns the runtime (the SPEC §12 loader
    /// followed by the bytes), then that runtime. Built in scratch memory past the free pointer.
    function _deploy(bytes32 id, bytes calldata x) private returns (address a) {
        assembly ("memory-safe") {
            let n := x.length
            let p := mload(0x40)
            let w := or(shl(248, 0x61), shl(232, add(n, 12)))
            w := or(w, shl(160, 0x80600c6000396000f3))
            w := or(w, shl(152, 0x61))
            w := or(w, shl(136, n))
            w := or(w, shl(64, 0x80600c6000396000f3))
            mstore(p, w)
            calldatacopy(add(p, 24), x.offset, n)
            a := create2(0, p, add(n, 24), id)
        }
        if (a == address(0)) revert CreateFailed(id);
    }

    function _record(bytes32 id, address a, uint256 length, uint256 level, uint8 fam, uint256 size) private {
        obj[id] = uint256(uint160(a)) | (length << 160) | (level << 224) | (uint256(fam) << 232);
        emit Stored(id, uint8(level), fam, uint64(length), uint32(size));
    }

    function _count(uint256 added, uint256 bytesAdded) private {
        if (added != 0) {
            objectCount += added;
            storedBytes += bytesAdded;
        }
    }
}
