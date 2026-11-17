// SPDX-License-Identifier: MIT
pragma solidity 0.8.28;

interface IGenomeStore {
    function info(bytes32 id) external view returns (address addr, uint64 length, uint8 level, uint8 family);
    function familyOf(uint8 profile) external pure returns (uint8);
}

/// @title  GenomeRegistry: reference assemblies and public genomes over GenomeStore
/// @notice A reference assembly is the ASSEMBLY record tree of SPEC §7 (one record per sequence:
///         name, sequence id, length, optional soft-mask layer id), with an optional LIST of
///         per-sequence layers (`genome/README.md`: the overview layer the browser draws whole
///         chromosomes from). A genome is a LIST record tree, its manifest: one record per sequence
///         and haplotype, naming the DELTA record tree that turns the reference sequence into the
///         haplotype (SPEC §8.1) and the id of the result, so that anyone who reads the reference
///         and the delta from chain state rebuilds the haplotype and checks it against that id.
///
///         Only curators add assemblies and genomes, and only public data belongs here (open
///         consent datasets such as the 1000 Genomes Project or GIAB): chain state cannot be erased,
///         so a genome without such consent must never be written, not even as a delta. An entry's
///         records are fixed once added. The curator who added it (while still a curator), or the
///         owner, can mark it withdrawn or superseded, which readers then hide, and can replace an
///         assembly's list of layers, which is derived data that readers check against the
///         sequences it describes. The owner appoints curators; passing ownership on changes no
///         curator's role. Sequence registration is open to anyone, since a sequence id is a
///         function of stored objects alone.
contract GenomeRegistry {
    uint8 public constant KIND_ASSEMBLY = 1;
    uint8 public constant KIND_LIST = 6;
    uint8 public constant FAM_REC = 16;
    uint8 public constant ACTIVE = 0;
    uint8 public constant WITHDRAWN = 1;
    uint8 public constant SUPERSEDED = 2;

    struct Sequence {
        uint8 profile;
        uint64 n;
        bytes32 top;
    }

    struct Assembly {
        bytes32 id;          // K(0x03 | 1 | 0x03 | count:u64 | top)
        bytes32 top;
        uint64 count;        // sequences
        bytes32 layersTop;   // LIST of per-sequence layers (0 when none)
        uint64 layersCount;
        address curator;
        uint64 time;
        uint8 status;
        string name;
        string meta;         // canonical JSON (source, checksums, licence)
    }

    struct Genome {
        bytes32 id;          // K(0x03 | 6 | 0x03 | count:u64 | top): the manifest's record-tree id
        bytes32 assemblyId;
        bytes32 top;
        uint64 count;        // manifest records (sequence x haplotype)
        address curator;
        uint64 time;
        uint8 status;
        string name;         // sample name
        string meta;         // canonical JSON (population, source, consent class, VCF checksum, filters)
    }

    IGenomeStore public immutable store;
    address public owner;
    mapping(address => bool) public isCurator;
    mapping(bytes32 => Sequence) private seqs;
    uint256 public sequenceCount;
    Assembly[] private assemblies;
    Genome[] private genomes;
    mapping(bytes32 => uint256) public assemblyIndex;   // id => index + 1
    mapping(bytes32 => uint256) public genomeIndex;     // id => index + 1

    event OwnerSet(address indexed owner);
    event CuratorSet(address indexed curator, bool enabled);
    event SequenceRegistered(bytes32 indexed id, uint8 profile, uint64 n, bytes32 top);
    event AssemblyAdded(bytes32 indexed id, uint256 index, bytes32 top, uint64 count, string name, address indexed curator);
    event GenomeAdded(bytes32 indexed id, bytes32 indexed assemblyId, uint256 index, string name, address indexed curator);
    event StatusSet(bytes32 indexed id, uint8 status, address indexed by);
    event LayersSet(bytes32 indexed id, bytes32 layersTop, uint64 layersCount, address indexed by);

    error NotOwner();
    error NotCurator();
    error NotStored(bytes32 top);
    error WrongFamily(bytes32 top);
    error Exists(bytes32 id);
    error Unknown(bytes32 id);
    error BadInput();
    error NotEntryCurator(bytes32 id);
    error Withdrawn(bytes32 id);

    modifier onlyOwner() {
        if (msg.sender != owner) revert NotOwner();
        _;
    }

    modifier onlyCurator() {
        if (!isCurator[msg.sender]) revert NotCurator();
        _;
    }

    constructor(address store_) {
        store = IGenomeStore(store_);
        owner = msg.sender;
        isCurator[msg.sender] = true;
        emit OwnerSet(msg.sender);
        emit CuratorSet(msg.sender, true);
    }

    function setOwner(address next) external onlyOwner {
        if (next == address(0)) revert BadInput();
        owner = next;
        emit OwnerSet(next);
    }

    function setCurator(address who, bool enabled) external onlyOwner {
        isCurator[who] = enabled;
        emit CuratorSet(who, enabled);
    }

    // ------------------------------------------------------------------------------- writes

    /// @notice Registers the sequence ids of stored trees (anyone): K(0x02 | profile | 0x03 | n | top).
    function registerSequences(uint8[] calldata profiles, bytes32[] calldata tops) external returns (bytes32[] memory ids) {
        if (profiles.length != tops.length) revert BadInput();
        ids = new bytes32[](tops.length);
        uint256 added;
        for (uint256 i; i < tops.length; ++i) {
            (address a, uint64 n,, uint8 fam) = store.info(tops[i]);
            if (a == address(0)) revert NotStored(tops[i]);
            uint8 want = store.familyOf(profiles[i]);
            if (want == 0 || fam != want) revert WrongFamily(tops[i]);
            bytes32 id = keccak256(abi.encodePacked(uint8(0x02), profiles[i], uint8(0x03), n, tops[i]));
            ids[i] = id;
            if (seqs[id].top != bytes32(0)) continue;
            seqs[id] = Sequence(profiles[i], n, tops[i]);
            ++added;
            emit SequenceRegistered(id, profiles[i], n, tops[i]);
        }
        sequenceCount += added;
    }

    /// @notice Adds a reference assembly (curators): its ASSEMBLY record tree and optional layers.
    function addAssembly(bytes32 top, bytes32 layersTop, string calldata name, string calldata meta)
        external
        onlyCurator
        returns (bytes32 id)
    {
        uint64 count = _records(top);
        uint64 layersCount = layersTop == bytes32(0) ? 0 : _records(layersTop);
        id = keccak256(abi.encodePacked(uint8(0x03), KIND_ASSEMBLY, uint8(0x03), count, top));
        if (assemblyIndex[id] != 0) revert Exists(id);
        assemblies.push(Assembly(id, top, count, layersTop, layersCount, msg.sender, uint64(block.timestamp), ACTIVE, name, meta));
        assemblyIndex[id] = assemblies.length;
        emit AssemblyAdded(id, assemblies.length - 1, top, count, name, msg.sender);
    }

    /// @notice Adds a public genome (curators): its manifest, a LIST record tree, over an assembly.
    function addGenome(bytes32 assemblyId, bytes32 top, string calldata name, string calldata meta)
        external
        onlyCurator
        returns (bytes32 id)
    {
        uint256 ai = assemblyIndex[assemblyId];
        if (ai == 0) revert Unknown(assemblyId);
        if (assemblies[ai - 1].status == WITHDRAWN) revert Withdrawn(assemblyId);
        uint64 count = _records(top);
        id = keccak256(abi.encodePacked(uint8(0x03), KIND_LIST, uint8(0x03), count, top));
        if (genomeIndex[id] != 0) revert Exists(id);
        genomes.push(Genome(id, assemblyId, top, count, msg.sender, uint64(block.timestamp), ACTIVE, name, meta));
        genomeIndex[id] = genomes.length;
        emit GenomeAdded(id, assemblyId, genomes.length - 1, name, msg.sender);
    }

    /// @notice Marks an assembly or a genome active, withdrawn or superseded: the curator who added
    ///         it, or the owner.
    function setStatus(bytes32 id, uint8 status) external {
        _editor();
        if (status > SUPERSEDED) revert BadInput();
        uint256 g = genomeIndex[id];
        if (g != 0) {
            Genome storage e = genomes[g - 1];
            _mayEdit(e.curator, id);
            e.status = status;
        } else {
            uint256 a = assemblyIndex[id];
            if (a == 0) revert Unknown(id);
            Assembly storage e = assemblies[a - 1];
            _mayEdit(e.curator, id);
            e.status = status;
        }
        emit StatusSet(id, status, msg.sender);
    }

    /// @notice Replaces an assembly's list of layers (0 for none): the curator who added it, or the
    ///         owner. Layers are derived data (a soft-mask layer is also named by the assembly's own
    ///         records; an overview is checked against the sequence tree it describes), so a list
    ///         registered wrongly, or one that gains a layer, can be set again.
    function setLayers(bytes32 id, bytes32 layersTop) external {
        _editor();
        uint256 a = assemblyIndex[id];
        if (a == 0) revert Unknown(id);
        Assembly storage e = assemblies[a - 1];
        _mayEdit(e.curator, id);
        uint64 layersCount = layersTop == bytes32(0) ? 0 : _records(layersTop);
        e.layersTop = layersTop;
        e.layersCount = layersCount;
        emit LayersSet(id, layersTop, layersCount, msg.sender);
    }

    // ------------------------------------------------------------------------------- reads

    function sequence(bytes32 id) external view returns (Sequence memory) {
        return seqs[id];
    }

    function sequencesOf(bytes32[] calldata ids) external view returns (Sequence[] memory out) {
        out = new Sequence[](ids.length);
        for (uint256 i; i < ids.length; ++i) out[i] = seqs[ids[i]];
    }

    function assemblyCount() external view returns (uint256) {
        return assemblies.length;
    }

    function genomeCount() external view returns (uint256) {
        return genomes.length;
    }

    function assemblyAt(uint256 i) external view returns (Assembly memory) {
        return assemblies[i];
    }

    function genomeAt(uint256 i) external view returns (Genome memory) {
        return genomes[i];
    }

    /// @notice Assemblies [start, start + count) (clipped to the end).
    function assembliesPage(uint256 start, uint256 count) external view returns (Assembly[] memory out) {
        uint256 end = _clip(start, count, assemblies.length);
        out = new Assembly[](end - start);
        for (uint256 i = start; i < end; ++i) out[i - start] = assemblies[i];
    }

    /// @notice Genomes [start, start + count) (clipped to the end).
    function genomesPage(uint256 start, uint256 count) external view returns (Genome[] memory out) {
        uint256 end = _clip(start, count, genomes.length);
        out = new Genome[](end - start);
        for (uint256 i = start; i < end; ++i) out[i - start] = genomes[i];
    }

    // ------------------------------------------------------------------------------- internals

    /// The owner, or a curator.
    function _editor() private view {
        if (msg.sender != owner && !isCurator[msg.sender]) revert NotCurator();
    }

    /// The owner, or the curator who added the entry.
    function _mayEdit(address curator, bytes32 id) private view {
        if (msg.sender != owner && msg.sender != curator) revert NotEntryCurator(id);
    }

    function _records(bytes32 top) private view returns (uint64) {
        (address a, uint64 count,, uint8 fam) = store.info(top);
        if (a == address(0)) revert NotStored(top);
        if (fam != FAM_REC) revert WrongFamily(top);
        return count;
    }

    /// The end of the page [start, start + count) of a list of n entries (start itself when empty).
    function _clip(uint256 start, uint256 count, uint256 n) private pure returns (uint256) {
        if (start >= n) return start;
        return count > n - start ? n : start + count;
    }
}
