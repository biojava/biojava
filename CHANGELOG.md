BioJava Changelog
-----------------

BioJava 7.5.0
==============================
### Added
* TM-align structure alignment: a Java port of TMalign.cpp (version 20220412), registered in
  `StructureAlignmentFactory` as "TM-align". It gives the same alignments, RMSDs and TM-scores as
  the C++ program, including its `-fast` search and the extra scores of `-a`, `-u` and `-d`.
  `TmAlign.alignAndGetResult` returns the full output, with the TM-scores normalized by either
  chain #1182
* `SubunitClustererParameters.setUseEntityIdForStructureComparison`: structure clustering
  compares subunits of the same entity with a single superposition of the residues their entity
  sequence matches, instead of a structure alignment, and merges each entity's subunits before
  aligning different entities. 6NHJ (3300 chains) takes 10 s instead of not finishing in
  15 minutes #1184
* `SuperPositionQCP.getRmsd(double[][], double[][], int)` and `superpose(double[][], double[][],
  int)`, which need no `Point3d` objects #1169
* `Calc.getTMScoreD0(int)` #1167
* `MultipleAlignmentTools.getStructureIdentifiers` and `getStructureNames` #1173
* `XMLHelper.newSecureDocumentBuilderFactory()`, a `DocumentBuilderFactory` protected against XML
  external entity (XXE) attacks #1176

### Performance
* Subunit clustering, and so quaternary symmetry detection, uses fast TM-align and the entity
  comparison above by default (see Changed). On 11 test assemblies the default clustering takes
  1.2 s instead of 11.6 s, with the same stoichiometries and symmetries #1189
* `SuperPositionQCP` is faster per call, e.g. 114 ns instead of 175 ns for 4 points #1169
* Space groups load from the bundled text file in about 90 ms instead of 355 ms on first use
  #1181

### Fixed
* Quaternary symmetry detection missed the symmetry of long twisted assemblies such as 6CL5,
  6GAO and 5JXC (C1 instead of C3): the rotation was fitted on subunit centers only #1171 #795
* CE-Symm joined all models of multi-model entries that are not NMR, such as X-ray ensemble
  refinements. Models are now joined only for multi-model biological assemblies #1172 #808
* Affine-gap pairwise alignment could not switch directly from a gap in one sequence to a gap in
  the other, giving worse alignments or forced mismatches #1175 #213
* The taxonomy ID of GenBank records was taken from the wrong `db_xref` (the first one for proxy
  readers, the last one in the file for `GenbankReader`). It now comes from the source's
  `taxon:` reference #1174 #617
* `EmblReader` kept only the last feature-table line of a record #923
* `GeneSequence.getSequence5PrimeTo3Prime()` returned the reverse instead of the reverse
  complement for the negative strand #1177
* `SuperPositionQCP` returned wrong or NaN superpositions for one point, two points (or any
  collinear points), identical collinear points and exact 2-folds superposed both ways, ignored
  its `centered` flag, and reused stale weights in unweighted calls after weighted ones #1169
  #1167 #914
* `Calc.getTMScore` used a negative or too small d0 for chains of up to 21 residues. It now uses
  0.5, as TM-score and TM-align do #1167
* `AlignmentTools.updateSuperposition` stored the global superposition as every block's, and threw
  a `NullPointerException` for alignments whose length was out of date #1167
* `SuperPositions` static methods could give wrong results when called from several threads
  #1167
* XML external entity (XXE) vulnerabilities in the structure XML parsers (`AFPChainXMLParser`,
  `MultipleAlignmentXMLParser`, `PdbPairXMLConverter`, `SiftsXMLParser`,
  `BiologicalAssemblyTransformation`) and in `XMLHelper` and the BLAST XML parser #1176 #1177
* `DSSPParser` read the fourth H-bond column into the wrong donor #1176
* `OptimalCECPMain.align` ignored the parameters set with `setParameters` #1176
* `QsAlignResult.setSubunitMap` had an off-by-one bounds check and failed on an empty map #1176
* `SearchIO` shared one parser across readers, so a file could report the previous file's BLAST
  program; the BLAST tabular program name kept its `# ` prefix #1177
* `InputStreamProvider` leaked a file descriptor for each `.zip`/`.jar` read #1177
* `PeptideProperties.getEnrichment(String, char)` recursed forever, and the aa-prop command line
  closed `System.out` when run without `-o` #1180
* The command-line `-file1`/`-file2` options of the structure aligners did not read mmCIF and
  BinaryCIF files #1173 #443
* `AlignmentTools.toConciseAlignmentString` depended on the map's iteration order #1173 #907
* `MultipleAlignmentWriter` and `MultipleAlignmentImpl.toString` threw when the ensemble had no
  structure identifiers #1173 #613
* Space group P n -3 n (222) could not be found by name, and centred groups parsed from a
  `symop.lib` file had no cell translations #1181
* `ProteinSequence` could not be built when fetching its parent nucleotide sequence from NCBI
  failed; the failure is now logged #1170
* Malformed CATH, SCOP, BLAST tabular, ABI and AAindex input gives a clear exception instead of
  `ArrayIndexOutOfBoundsException`, and many streams are now closed on all paths #1176 #1177
  #1180

### Changed
* `SubunitClustererParameters` defaults: TM-align instead of CE, `optimizeAlignment` false (so
  TM-align runs its fast search) and `useEntityIdForStructureComparison` true. With the default
  thresholds the 11 test assemblies keep their stoichiometries and symmetries, but structure-only
  clustering on TM-score can change, e.g. 1AON is A14B7 instead of A7B7C7. To use CE, also set
  `optimizeAlignment` to true #1189
* Affine-gap alignments and scores can change with the gap transition fix above. Ties keep their
  previous alignment #1175
* Space groups are loaded from CCP4's current `symop.lib` instead of `spacegroups.xml`. This
  adds the settings `P 1 21/n 1` and `P 1 21/a 1`; the other 265 groups are unchanged #1181
* `biojava-aa-prop` no longer depends on `biojava-structure`, and `biojava-core` no longer
  depends on JAXB. Projects that got these through them must declare them directly
* Less noisy logging of R-free and R-work when reading mmCIF files
* Javadoc cleanup across the modules that stay in BioJava 8: formatting, typos and lint warnings

### Deprecated
* The space group XML (JAXB) API, for removal in 8.0: the `org.biojava.nbio.structure.xtal.io`
  package, `SpaceGroup.toXML()` and `SymoplibParser.parseSpaceGroupsXML(InputStream)` #1181
* `StringManipulationHelper.equalsToXml`, which was never implemented #1177

BioJava 7.4.0
==============================
### Added
* `PairwiseStatisticsAligner`, which computes the score, number of identical positions, length
  and start and end of a pairwise alignment without a traceback, with memory linear in the
  length of the target. It follows the same recurrence and tie-breaking as `SmithWaterman`
  (local) and `NeedlemanWunsch` (global), so the statistics are those of the alignment they
  return. Intended for all-against-all comparisons such as clustering sequences #1164

### Performance
* Faster pairwise alignment: substitution scores are looked up in a table built once per
  alignment instead of scanning the matrix compound lists for every cell, and the dynamic
  programming fill no longer allocates a traceback pointer array per cell #1164
* `Alignments.getAllPairsScores` and the pairwise stage of `getMultipleSequenceAlignment` no
  longer build an alignment per pair for `GLOBAL`, `LOCAL`, `GLOBAL_IDENTITIES` (the default)
  and `LOCAL_IDENTITIES` scoring: each pair is aligned by `PairwiseStatisticsAligner`, with the
  same scores. All pairs of 100 proteins of about 300 residues take about 2.2-2.7x less time
  #1166

### Fixed
* `CDSSequence.getCodingSequence()` returned the reverse instead of the reverse complement for
  negative-strand transcripts, and so did `TranscriptSequence.getDNACodingSequence()` and
  `getProteinCDSSequences()`, which translated the wrong sequence #1160 #1016
* Lazy loading of GenBank files with several records read every record's sequence from the wrong
  offset. Offsets now account for line endings (LF, CRLF or CR) and parser lookahead #1159
* `SmithWaterman` with a linear gap penalty threw `ArrayIndexOutOfBoundsException` when no cell
  scored above zero; it now returns an empty alignment, as with affine gaps #1164
* Pairwise alignment of an empty query threw `ArrayIndexOutOfBoundsException`. `SmithWaterman`
  now returns an empty alignment and `NeedlemanWunsch` scores it #1164
* `UserConfiguration` logs each of its configuration warnings (e.g. no PDB or cache directory
  set) once per JVM, rather than every time an `AtomCache` is created

### Changed
* Negative-strand coding sequences and the proteins translated from them change with the
  `CDSSequence` fix above. Code that complemented them to work around the bug must stop doing so
  #1160
* Library upgrades: jackson-databind 2.18.11, guava 33.7.1-jre #1157 #1163 #1165

BioJava 7.3.0
==============================
### Added
* Fetching, caching and display of electron density and cryo-EM maps #1134
* Checksum verification (MD5, SHA-1, SHA-256) in `FileDownloadUtils`, replacing the previous
  stub. Downloads from `files.wwpdb.org` and `files.rcsb.org` are checksummed from their `ETag`
  without a second request #1133
* `HttpStatusException`, so callers can tell "not there" from a transport failure #1133
* `FileDownloadUtils.downloadFileWithValidation()`, which downloads and validates over a single
  connection #1133
* `LocalPDBDirectory.getMiddleHash(String)`, computing the two-character directory from the
  right so that it is correct for both short and extended PDB IDs #1133
* Support for the ECOD distribution format introduced at v294.1 #1141 #1139
* `StructureInterfaceList.clusterInterfaces()`, which clusters interfaces starting from any
  given clusters and with a custom identifier pair for matching (e.g. `ENTITY_ID_PAIR`)

### Performance
* Contact calculation is about 1.5x faster: squared distances compared against a squared cutoff,
  primitive arrays in `GridCell` instead of boxed lists, and a pre-sized `AtomContactSet` #1147
* ASA calculation is about 1.2-1.3x faster, by the same replacement of objects with flat
  primitive arrays in the hot loops #1148
* Interface clustering in `StructureInterfaceList.getClusters()` uses a greedy leader algorithm
  instead of single linkage, needing at most n(n-1)/2 contact overlap scores and usually far fewer.
  For 1gav (690 interfaces) it takes 45 ms instead of 8.3 s
* `EcodInstallation.getVersion()` reads the file header instead of parsing every domain. The
  current release is 653 MB and holds nearly three million records #1141

### Fixed
* CATH downloads use https and check the response before caching it. The previous http URL began
  redirecting, and the redirect body was cached as classification data #1133 #1138
* CATH parsing no longer throws `ArrayIndexOutOfBoundsException` on blank or truncated lines, and
  cached files are validated before being used #1145
* Chemical component downloads reject redirects and error responses rather than caching them #1133
* Redirects that `HttpURLConnection` does not follow by itself - 307, 308, and any that change
  http to https - are now followed #1151 #1149
* `FileDownloadUtils`: the `hash` argument was ignored by one overload; downloads could be
  silently truncated; temporary files leaked on failure; `validateFile` threw on a file with no
  parent directory and on an empty `.size` sidecar #1133
* mmCIF writer emits the entry identifier as a data item, so `getPdbId()` survives a
  write-then-read round trip #1144 #1143
* `StructureInterfaceList.removeInterfacesBelowArea()` clears the cached clusters, which kept
  the removed interfaces
* The ECOD read lock is left balanced when a download fails, so the original error is no longer
  replaced by `IllegalMonitorStateException` #1150
* `FileParsingParameters.setParseCAOnly(true)` keeps only C-alpha atoms when reading mmCIF and
  BinaryCIF, as it does for PDB files. Since the unified CIF parser it had dropped only non-CA
  carbons, keeping every N, O and S atom. Groups and chains that hold no C-alpha (waters,
  ligands, nucleotides) are no longer created at all in this mode
* Resolution parsing warns only when the values actually differ

### Changed
* `createValidationFiles()` now defaults to `ETagPolicy.USE_IF_HEX_DIGEST`, so existing callers
  begin recording checksums where the server offers one #1133
* `StructureInterfaceList.getClusters()`: interfaces with most residue contacts are taken first as
  cluster representatives, and `StructureInterfaceCluster.getAverageScore()` is now the average
  score of the members merged into the representative rather than over all pairs of members
* Integration tests run nightly rather than on every pull request #1137 #1135
* Tests migrated to JUnit 5 #1125 #1126 #1038
* Library upgrades #1130 #1132

### Removed
* The `junit-addons` test dependency, no longer needed after the JUnit 5 migration #1126

BioJava 7.2.6
==============================
### Fixed
* Parsing of PDBx/mmCIF with empty database_PDB_rev.date

BioJava 7.2.5
==============================
### Fixed
* Fix NPE in Structure.toMMCIF() for some PDB entries (e.g. 2G10)
* Maven plugin duplication in main pom.xml
* Fixes for SonarQube S1155
* Some library upgrades

BioJava 7.2.4
==============================
### Fixed
* Edge case in quaternary symmetry calculation #1120

BioJava 7.2.3
==============================
### Fixed
* Don't use label_seq_id in mmCIF output for non-polymers #1116

BioJava 7.2.2
==============================
### Fixed
* mmCIF parsing: entity type should be case insensitive #1109
* Upgraded to latest version of ciftools-java, fixes mmCIF parsing performance issues in some edge cases https://github.com/rcsb/ciftools-java/issues/13
* Added safeguards for `Structure.get*Chain*()` methods #1111

BioJava 7.2.1
==============================
### Fixed
* More lenient mmCIF parsing to be able to parse [PDB-IHM](https://pdb-ihm.org/) entries, some more edge cases #1108

BioJava 7.2.0
==============================
### Fixed
* More lenient mmCIF parsing to be able to parse [PDB-IHM](https://pdb-ihm.org/) entries #1106
* Now AsaCalculator main constructor will use first model only instead of all #1107 

### Added
* New constructor for AsaCalculator to provide Structure and model #1107

BioJava 7.1.4
==============================
### Fixed
* More lenient mmCIF parsing, now can read files produced by [Gemmi](https://gemmi.readthedocs.io/en/latest/) #1103
* Javadocs: all javadoc lint errors fixed
* Plugin updates and fixed issues in maven release process

BioJava 7.1.3
==============================
### Fixed
* Bug in symmetry detection #1101 and rcsb/symmetry#118

BioJava 7.1.2
==============================
### Fixed
* Brought back a command line argument for protein comparison tool #1096
* Upgraded the log facade framework to slf4j2 #1094
* Code smell fixes (Sonar issues S2293, S1319) #1095 #1091
* Various small fixes
### Removed
* Removed capability of automatic download/caching of PDB archive files in MMTF format, following deprecation 
by RCSB PDB. Code to encode/decode in MMTF format is still in place #1099

BioJava 7.1.1
==============================
### Fixed
* Now mmCIF files that have no author fields in atom_site can be read (e.g. from PyMol or ESMAtlas) #775 #1083
* No evaluations of arguments in debug level log statements #1086 #789

### Removed
* Minor removal from biojava-core: FileDownloadUtils::copy, replaced by Files::copy

BioJava 7.1.0
==============================
### Added
* Class `FastaStreamer` to read FASTA-formatted files using Java streams

### Fixed
* Various minor fixes for code smells
* Some dependency upgrades
* Now using Jakarta as the JAXB implementation #1076 
* Fixed SCOP URL #1077


BioJava 7.0.2
==============================
### Added
* Some more categories related to entity are now written in mmCIF writer #1063

### Fixed
* Not declaring anymore unchecked exceptions in signatures #1062

BioJava 7.0.1
==============================
### Fixed
* The jar packages now contain pom.properties files #1057
* Some minor improvements in a few biojava-structure methods #1058

BioJava 7.0.0
==============================
### Breaking
* BioJava is now compiled at JDK 11 compatibility level. It will not work anymore under older JREs (e.g. JRE 8). 
This is the main reason for the major version bump.

### Added
* Better handling of downloads: file download validation #1024

### Fixed
* Upgrade to latest ciftools-java, fixes non-US locale issue #1049
* Issue with some edge cases in CIF parsing #1054
* Minor security issue #1046
 

BioJava 6.1.0
==============================
### Added
* GenBankWriterHelper - method that uses the original locus line rather than creating a new one, preventing loss of information
* GenBankReader - the ability to successfully parse GenBank files with a LOCUS ID containing white space
* GenBankReader - the ability to successfully parse GenBank files missing a LOCUS ID
* Aromaticity calculation in biojava-aa-prop module

### Fixed
* GenBankWriter - String Formatter error when key or value of Qualifier has character "%", #886
* GenBankWriter - outputting db_xref feature qualifiers
* GenBankWriter - outputting the accession version and GI ID
* GenBankWriter - outputting feature locations containing joins and partial locations
* GenBankReader - reading locations split over multiple lines
* GenBankReader - set if feature qualifier values require quotes
* Local alignment with linear gap penalty was producing an NPE, #1036
* New default server for PDB files. Note that from Aug 2023 older versions of BioJava will 
not be able to fetch PDB files unless PDB.FILE.SERVER system property is used to override 
the default server
* Dependency upgrades
* Some bug and security fixes

BioJava 6.0.5
==============================
### Fixed
* Null handling in a few places related to loading PDB, CIF, mmtf files (issue introduced in 6.0.0). #1019

BioJava 6.0.4
==============================
### Fixed
* Log4j dependency upgraded to 2.17.1 to avoid new vulnerabilities
* Some new tests
* Fixes in tests and docs
* Bugfix in LocalProteinDomainParser #1009 

BioJava 6.0.3
==============================
### Fixed
* Log4j dependency upgraded to 2.16.0, to avoid log4hshell vulnerability

BioJava 6.0.2
==============================
### Fixed
* Log4j dependency upgraded to 2.15.0, to avoid log4hshell vulnerability
* PDB and mmCIF resolution parsing fixes. #1000

BioJava 6.0.1
==============================
### Fixed
* Now actually runnable in a java-8 JRE. Previous release 6.0.0 had a java-11 dependency that made it incompatible. #996
* Switch JAXB to glassfish implementation for better java 15+ support. Now biojava should run under a java-15 JRE. #996

BioJava 6.0.0 
==============================
Note that BioJava 6.0.0 was intended as java-8 runtime compatible. However, a java-11 dependency crept in making it java-8 incompatible. Please use 6.0.1 instead.
### Removed
* All code related to All-vs-All structural alignments db calculation and access
* JFatCatClient and all code depending on it
* PDP domain providers (depended on JFatCatClient)
* Support for retrieving structure data with prefix "PDP:" (AtomCache, StructureIO)
* RemoteScopInstallation consuming data provided by source.rcsb.org
* The whole `org.biojava.nbio.structure.rcsb` package, a client for the legacy RCSB PDB APIs (disappearing in Nov 2020)
* The whole `org.biojava.nbio.structure.validation` package
* The `org.biojava.nbio.structure.domain.PDBDomainProvider` class to pull domain definitions from legacy RCSB PDB APIs
* Support for automatically fetching dssp files from RCSB (`org.biojava.nbio.structure.secstruc.DSSPParser.fetch()`)
* `org.biojava.nbio.structure.PDBStatus`: simplified `Status` enum to 3 states, with OBSOLETE now called REMOVED
* `org.biojava.nbio.structure.PDBStatus`: removed `getReplacement` and `getReplaces` 
* Removed `org.biojava.nbio.structure.io.mmcif` package
* Removed functionality to write isolated CIF headers from `FileConvert`
* Removed `org.biojava.nbio.structure.io.mmtf.MmtfUtils.setUpBioJava()`
* Removed from `org.biojava.nbio.structure.Chain` interface: `getParent()`, `setParent()`, `getAtomLigands()`, `getSwissprotId()`, `setSwissprotId()`, `getInternalChainID()`, `setInternalChainID()`, `getChainID()`, `setChainID()`
* Removed from `org.biojava.nbio.structure.Structure` interface: `findChain()`, `getId()`, `setId()`, `getChainByPDB()`, `getCompoundById()`, `getResidueRanges()`, `getRanges()`
* Removed from `org.biojava.nbio.structure.StructureTools` : `isNucleicAcid()`, `isProtein()`, `getPredominantGroupType()`, `isChainWaterOnly()`, `isChainPureNonPolymer()`, `getReducedStructure()`
* Removed `org.biojava.nbio.structure.io.SandboxStyleStructureProvider`
* In `org.biojava.nbio.structure.align.xml.MultipleAlignmentXMLParser` made all methods private except `parseXMLfile`

### Breaking API changes
* Extracted `StructureIO.StructureFiletype` enum to `org.biojava.nbio.structure.io.StructureFiletype` (supports `PDB`, `MMTF`, `CIF`, and `BCIF`)
* `org.biojava.nbio.structure.align.util.AtomCache`: removed `setUseMmCif`, `setUseMmtf`, `isUseMmCif`, and `isUseMmtf` - replaced by `setFiletype` and `getFiletype` that controls parsed content via the `StructureFiletype`
* `org.biojava.nbio.structure.io.MMCIFFileReader` is now effectively `org.biojava.nbio.structure.io.CifFileReader`
* Moved `org.biojava.nbio.structure.io.mmcif.model.DatabasePdbrevRecord` to `org.biojava.nbio.structure.DatabasePDBRevRecord.java`
* Moved all chem-comp model classes from `org.biojava.nbio.structure.io.mmcif.chem` to `org.biojava.nbio.structure.chem`
* Moved all chem-comp parsing classes from `org.biojava.nbio.structure.io.mmcif.chem` to `org.biojava.nbio.structure.io.cif`
* Moved classes in `org.biojava.nbio.structure.io.mmcif` to `org.biojava.nbio.structure.chem`
* Fixed `CRC64Checksum#public void update(byte[] b, int offset, int length)` to use the `length` argument correctly as specified in `java.util.zip.Checksum` interface.
* In `SubstructureIdentifier`, `StructureName`, `EcodDomain`, `ScopDomain` : `getPdbId()` returns `PdbId` object instead of `String`.
* Removed `DownloadChemCompProvider.useDefaultUrlLayout` with a more flexible system to provide templated URLs `DownloadChemCompProvider.setChemCompPathUrlTemplate()` and `DownloadChemCompProvider.setServerBaseUrl()`
* In `Structure` (and `StructureImple`), the accessor methods `String getPdbId()` and `setPdbId(String)` were previously depricated. They were revived in BioJava 6.0.0 but as `PdbId getPdbId()` and `setPdbId(PdbId)` instead.n
* `GeneSequence#public ExonSequence addExon(AccessionID accession, int begin, int end)` no longer declares a checked exception #966

### Added
* New `keywords` field in `PDBHeader` class, populated by PDB and mmCIF parsers #946
* OBO parsing now supports multiple altids, #960
* New class `PdbId` that wrapps a PDB Identifier and handles conversion between current short PDBID format and upcoming extended PDBID format #930

### Fixed
* Correct chain assignment to entities when parsing PDB/mmCIF without entity information (in cases with more than 3 chains per entity) #931
* Dealing with chain ids correctly when parsing bonds in PDB-format files #943 #929

BioJava 5.4.0
=============
### Added
* Minimal read support for mmCIF files with branched entities (upcoming PDB release July 2020). The new entity type is understood now but branched entities are still treated as non-polymers within BioJava. #868
* InterfaceFinder class to find interfaces of a given PDB assembly #867
* New switch in Subunit clusterer `useEntityIdForSeqIdentityDetermination` #857 #859

### Changed
* Now genbank parser will allow 5'<3' for circular DNA #855

### Fixed
* Issue in bonds between atoms of different alt locs (https://github.com/rcsb/mmtf/issues/44) #854
* Upgrade ciftools-java dependency to latest java-8 compatible release 0.7.1

BioJava 5.3.0
=============
### New features
* Support for reading structures from [binary cif format](https://github.com/dsehnal/BinaryCIF) in structure module, thanks to  [CIFTools-java library](https://github.com/rcsb/ciftools-java). Thanks @JonStargaryen 
* Reading structures from mmCIF via new parser from [CIFTools-java library](https://github.com/rcsb/ciftools-java). Much better read performance than existing parser. Both parsers still live alongside in BioJava 5.3.0, with default still being the BioJava native one. 

### Bug fixes
* 8x performance increase in reading (non-gzipped) MMTF files thanks to [mmtf-java](https://github.com/rcsb/mmtf-java) dependency upgrade to 1.0.9
* Bug fixes in MMTF file reading, #671 #850 
* Bug fix in OBO reading, where only one synonym was saved, #836 
* Bug fix in Genbank LOCUS line parsing #833 
* Bug fix in PDB file reading of MTRIX records #845 
* Bug fix in GenbankReader #800 #829 
* Dependencies and maven plugin upgrades

BioJava 7.0.0
==============================
### Breaking
* BioJava is now compiled at JDK 11 level. It will not work anymore under older JREs (e.g. JRE 8). 
This is the main reason for the major bump.

### Added
* Better handling of partial downloads 

### Fixed
* Issue with some edge cases in CIF parsing: #1054
 

BioJava 5.2.1
=============
### Bug fixes

* 2 bugfixes in ASA calculation introduced in 5.2.0: calculation would fail when an atom had no neighbors or when supplying a 0-length atom array, #824
* Fixes in bioassembly creation, where EntityInfo objects weren't correctly cloned and wired #825
* More efficient interface ASA calculation in NCS cases #823
* Add EntityInfo to reduced structure #822 

BioJava 5.2.0
=============

### New Feature
* new algorithm for ASA computation. It is much faster on large molecules. #820

### Bug fixes
* Fix broken tests #809 & ed7fb66
* Add tests for new GenBank formats (confirmed that the parser worked) #811
* Fix exceptions displaying CE-Symm results #816 #817
* Merge in bug fixes from the 4.2.x series (4.2.6 through 4.2.12)

BioJava 5.1.1
=============
Note this is the first version of BioJava that will run under 9, 10 or 11 JREs. It is still fully compatible with Java 8.

### Bug fixes
* Chain identifiers for generated bioassemblies now more explicit, #801
* Adapted BioJava to run under 9, 10 and 111 JREs, #804 

BioJava 5.1.0
=============
### New feature
* ABI tracer ported from legacy biojava, #769, thanks @MaxGreil

### Bug fixes
* Performance improvement for secondary structure calculation, #789
* Fixed issue #731
* Improved alt locs docs and some fixes, #778
* Jmol dep updated to 14.29.17
* Fixed issue #712
* Fixed issue #791
* Fixed issue #797
* Fixed issue #784

BioJava 5.0.2
=============
### Bug fixes
* Fixed issue #770
* Upgraded to latest mmtf-java 1.0.8

BioJava 5.0.1
=============
### Bug fixes
* Fixed issue #767
* Fixed issue #761
* Pom fixes for mvn site
* Some logging fixes

BioJava 5.0.0
=============

This release contains [1,170 commits](https://github.com/biojava/biojava/compare/biojava-4.2.11...biojava-5.0.0) from 19 contributors.

Requires Java 8 or newer.

### New features

#### biojava-alignment
* New utlity methods for sequence alignment objects (gap, similarity and coverage).

#### biojava-structure
* The data structures to represent 3D macromolecules now follow the mmCIF data model.
* [MMTF format](http://mmtf.rcsb.org/) support.
* Symmetry detection algorithms overhaul: better symmetry detection for tertiary and quaternary structure levels.
* New method and data structures for the clustering of protein subunits at the sequence and structure levels.
* New method to align biological assemblies, see `org.biojava.nbio.structure.align.quaternary.QsAlign`.
* New algorithms for base-pair geometry in nucleic acids.
* New SuperPosition interface for different 3D-structure superposition algorithms, see `org.biojava.nbio.structure.geometry.SuperPosition`.
* Geometry-related API now more consistently based on vecmath interfaces.

### Changed
* For short structure selections (e.g. 1abc.A:1-100), ligands within 5A will be included
* Symmetry expansion for bioassembly creation is now by default happening via adding new chains instead of new models. 
* Make objects serializable for compatibility with big data frameworks (e.g. Spark).

### Breaking API changes

* module biojava-phylo merged into biojava-alignment. The package namespace stays the same (`org.biojava.nbio.phylo`).
* module biojava-sequencing merged into biojava-genome. Package `org.biojava.nbio.sequencing.io.fastq` is now `org.biojava.nbio.genome.io.fastq`
* `org.biojava.nbio.structure.Compound` -> `org.biojava.nbio.structure.EntityInfo`
* `org.biojava.nbio.structure.io.util.FileDownloadUtils` -> `org.biojava.nbio.core.util.FileDownloadUtils`
* `org.biojava.nbio.structure.symmetry.core.AxisAligner` -> `org.biojava.nbio.structure.symmetry.axis.AxisAligner`
* `org.biojava.nbio.structure.symmetry.core.Subunits` -> refactored into several classes in `org.biojava.nbio.structure.cluster`: Subunit, SubunitCluster, SubunitClusterer
* `org.biojava.nbio.structure.align.helper.AlignTools` -> `org.biojava.nbio.structure.align.helper.AlignUtils`
* All deprecations introduced in 4.0.0 or before were removed.

### General

* Javadocs improvements across the board.
* All tests are now Junit4.
* Updated dependency versions (guava, slf4j, and log4j).

### Bug fixes
A very long list.

BioJava 4.2.11
==============

release date: January 11th 2018
This release contains [3](https://github.com/biojava/biojava/compare/biojava-4.2.10...biojava-4.2.11) commits from 1 contributor.

### Bug fixes
- Updated hmmer scan web service URL to https.

BioJava 4.2.10
==============

release date: December 11th 2017
This release contains [7](https://github.com/biojava/biojava/compare/biojava-4.2.9...biojava-4.2.10) commits from 2 contributors.

### Bug fixes
- Fixed issue #659
- Fixed issue #715

BioJava 4.2.9
=============

release date: October 19th 2017
This release contains [15](https://github.com/biojava/biojava/compare/biojava-4.2.8...biojava-4.2.9) commits from 2 contributors.

### Bug fixes
- Some fixes to PDB file parsing CONECT/LINK records
- Updated URLs for external resources


BioJava 4.2.8
=============

release date: July 6th 2017
This release contains [15](https://github.com/biojava/biojava/compare/biojava-4.2.7...biojava-4.2.8) commits from 3 contributors.

### Bug fixes
- Small additions to AlignedSequence in core module to better support pipelines that use 4.2.x
- URLs adapted to latest RCSB PDB convention #682

BioJava 4.2.7
=============

release date: March 7th 2017
This release contains [8](https://github.com/biojava/biojava/compare/biojava-4.2.6...biojava-4.2.7) commits from 4 contributors.

### Bug fixes
- Fix for hmmer web service in biojava-ws #640
- Fix in chromosome mapping tool #636

BioJava 4.2.6
=============

release date: February 17th 2017
This release contains [12](https://github.com/biojava/biojava/compare/biojava-4.2.5...biojava-4.2.6) commits from 4 contributors.

### Bug fixes
* Fix for problem in chain cloning, #631
* Several bug fixes and better error check in quaternary symmetry detection code

BioJava 4.2.5
=============

release date: December 7th 2016
This release contains [30](https://github.com/biojava/biojava/compare/biojava-4.2.4...biojava-4.2.5) commits from 7 contributors.

### Bug fixes

* Fix for new phosphositeplus.org format, #610
* org.biojava.nbio.genome.parsers.gff.Location union() and intersect() now work correctly, #355
* Minor addition of crystallographic metadata fields to handle legacy PDB entries
* Jmol interchange format is now mmCIF, allowing for multiletter chain ids
* Update to latest jmol 14.6.2_2016.08.28
* A few minor bug fixes

BioJava 4.2.4
=============

release date: July 29th 2016
This release contains over [17](https://github.com/biojava/biojava/compare/biojava-4.2.3...biojava-4.2.4) commits from 4 contributors.

### Bug fixes

* NCBI links now using https (see [NCBI's announcement](http://www.ncbi.nlm.nih.gov/news/06-10-2016-ncbi-https/) )
* CATH links redirected to new server http://release.cathdb.info/
* SCOP default location now points to the Berkeley server after demise of Scop at MRC LMB
* Fixed important bug in mmCIF writing where structures with multiple models were written with identical coordinates
* Fixed bug in Group cloning where chemical components weren't cloned
* Added utility class for Chromosome mapping

BioJava 4.2.3
=============

release date: July 28th 2016
This release contains over [13](https://github.com/biojava/biojava/compare/biojava-4.2.2...biojava-4.2.3) commits from 2 contributors.

### Bug fixes

* mmCIF file writing: special fields (e.g. containing hyphens) are now correctly written
* General improvements in mmCIF file read and write

BioJava 4.2.2
=============

release date: June 14th 2016
This release contains over [31](https://github.com/biojava/biojava/compare/biojava-4.2.1...biojava-4.2.2) commits from 5 contributors.

### Bug fixes

This is a bug-fix release

* CE-Symm features and bug fixes
 - Better data structures for symmetry axes (particularly for hierarchical symmetry)
 - Fix bug with symmetry axis positioning
 - Optimization includes all symmetry repeats for hierarchical symmetry
* Update of protein modifications to latest version,
  - including new glycans and chromophores
  - Updating naming definitions to latest conventions


BioJava 4.2.1
=============

release date: May 3rd 2016
This release contains over [31](https://github.com/biojava/biojava/compare/biojava-4.2.0...biojava-4.2.1) commits from 7 contributors.

### Bug fixes

Biojava-structure

- Nucleotide bonds are now generated
- BIO: identifiers are now correctly handled
- Several fixes for CE-Symm
- Substructures now contain seqres groups (isse #449)
- Structures containing insertion codes are now written correctly to mmCIF
- AtomCache now uses the correct default parsing parameters (issue #455)
- Fixed problem with some atom charges that weren't being added
- CATH updated to 4.0.0
- Better ECOD javadocs (issue #452)

Biojava-structure-gui
- Removed javaws dependency (issue #459)

BioJava 4.2.0
=============

release date: March 10th 2016

This release contains over [750](https://github.com/biojava/biojava/compare/6f8d796fee92edbbcd001c33cdae4f15c5480741...biojava-4.2.0) commits from 16 contributors.

BioJava 4.2.0 offers many new features, as well several bug-fixes.

-   Requires Java 7
-   Better logging with SLF4J

### New Features

#### biojava-core

-   New SearchIO framework including blast xml parser

#### biojava-structure

-   Secondary structure assignment (DSSP compatible)
-   Multiple Structure Alignments
    -   New MultipleStructureAlignment datastructure supporting flexible and order-independent alignments
    -   MultipleMC algorithm
        - Can use any pairwise StructureAlignment implementation
    -   serialize and parse multiple structure alignments as XML files, output as Text, FatCat, FASTA, Rotation Matrices, etc.
-   More complete mmCIF and cif parsing
    -   Parse bonds, sites, charges
    -   Better support for non-deposited pdb and mmcif files
-   Include CE-Symm algorithm for finding internal symmetry (Myers-Turnbull, 2014)
-   Replaced internal graph datastructures with Jgraph
-   Unified StructureIdentifier framework
-   Improved chemical component framework, now by default providing full chemical description by using DownloadChemCompProvider
-   Optimised memory usage of Residue/Atoms

#### biojava-structure-gui  

-   MultipleAlignmentGUI for visualizing Multiple Structure Alignments with Jmol
-   SymmetryDisplay for visualizing internal symmetry

#### biojava-phylo  

-   Use `Forester 1.038`
-   Significant bug fixes
-   use `SubstitutionMatrices` in the core module (instead of imported Jalview matrices)
-   use `Sequence` and `Compound` classes from the alignment module
-   provide some Wrapper methods to communicate with forester
-   decouple distance matrix calculation from tree constructor
-   provide methods for common distance matrix calculations and framework for user-defined distances
-   update the forester version to have the correct NJ tree constructor
-   correct some of the tree evaluator statistics.

BioJava 4.1.0
=============

release date: June 24th 2015

### New Features:

- New algorithm for multiple structure alignments
- Improved visualization of structural alignments in Jmol
- Support for the ECOD protein classification
- Better mmCIF support: limited write support, better parsing

BioJava 4.0.0
=============

release date: January 30th 2015

### New Features:

- General
  - Consistent error logging. SLF4J is used for logging and provides adaptors for all major 
  logging implementations. (many contributors, including @benjamintboyle and @josemduarte)
  - Improved handling of exceptions (@dmyersturnbull)
  - Removed deprecated methods
  - Expanded the BioJava tutorial (@andreasprlic, @josemduarte, and @sbliven)
  - Updated dependencies where applicable
  - Available on Maven Central (@andreasprlic and @heuermh)
- biojava3-core
  - Improved Genbank parser, including support for feature records, qualifiers, and nested 
  locations. (@paolopavan and @jgrzebyta)
- biojava3-structure
  - Better support for crystallographic information, including crystallographic operators, 
  unit cells, and protein-protein interfaces. (@josemduarte)
  - Better organization of downloaded structure files (set using the PDB_DIR and PDB_CACHE_DIR 
  environmental variables) (@sbliven)
  - Better command-line tools for structure alignment (@sbliven)
  - New algorithm for symmetry detection in biological assemblies (@pwrose)
  - New algorithm for fast contact calculation, both intra-chain and inter-chain (@josemduarte)
  - Support for Accessible Surface Area (ASA) calculation through and implementation of 
  the Shrake & Rupley algorithm, both single-thread and parallel (memory permitting) (@josemduarte)
  - Support for large structures (memory permitting) and multi-character chain IDs.
  - Default to mmCIF file format, as recommended by the wwPDB

This version is compatible with Java 6, 7, and 8.

### Upgrading 
Since we renamed all package names to be consistent across the whole project, 
there will be import errors when upgrading to this version. These can automatically get resolved 
by IDEs such as Eclipse or IntelliJ by selecting the Optimize Import menu item.

BioJava 3.1.0
=============

release date: August 25th 2014

While most development is going towards the upcoming 4.0.0 release, this release provides 
bug fixes and a few new features:

- CE-CP version 1.4, with additional parameters
- Update to SCOPe 2.04
- Improvements in FASTQ parsing
- Fix bugs in PDB parsing
- Minor fixes in structure alignments

This version is compatible with Java 6 and 7.

BioJava 3.0.8
=============

release date: March 25th 2014

New Features:

- New Genbank writer
- New parser for Karyotype file from UCSC
- New parser for Gene locations from UCSC
- New parser for Gene names file from genenames.org
- New module for Cox regression code for survival analysis
- New calculation of accessible surface area (ASA)
- New module for parsing .OBO files (ontologies)
- Improved representation of SCOP and Berkeley-SCOP classifications
 
BioJava 3.0.7
=============

release date: September 23rd 2013

New features:

- added a basic genbank parser 
- fixed a problem when translating codons with N 
- now can infer bonds in protein structures 
- added support to parse mmcif records for organism and expression system 
- many small bug fixes and improvements
