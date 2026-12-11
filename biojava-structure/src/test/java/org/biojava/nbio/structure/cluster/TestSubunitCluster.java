/*
 *                    BioJava development code
 *
 * This code may be freely distributed and modified under the
 * terms of the GNU Lesser General Public Licence.  This should
 * be distributed with the code.  If you do not have a copy,
 * see:
 *
 *      http://www.gnu.org/copyleft/lesser.html
 *
 * Copyright for this code is held jointly by the individual
 * authors.  These should be listed in @author doc comments.
 *
 * For more information on the BioJava project and its aims,
 * or to join the biojava-l mailing list, visit the home page
 * at:
 *
 *      http://www.biojava.org/
 *
 */
package org.biojava.nbio.structure.cluster;

import static org.junit.Assert.*;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.biojava.nbio.core.exceptions.CompoundNotFoundException;
import org.biojava.nbio.structure.AminoAcidImpl;
import org.biojava.nbio.structure.Atom;
import org.biojava.nbio.structure.AtomImpl;
import org.biojava.nbio.structure.Chain;
import org.biojava.nbio.structure.ChainImpl;
import org.biojava.nbio.structure.EntityInfo;
import org.biojava.nbio.structure.Group;
import org.biojava.nbio.structure.ResidueNumber;
import org.biojava.nbio.structure.Structure;
import org.biojava.nbio.structure.StructureException;
import org.biojava.nbio.structure.StructureIO;
import org.biojava.nbio.structure.StructureImpl;
import org.biojava.nbio.structure.StructureTools;
import org.biojava.nbio.structure.align.StructureAlignmentFactory;
import org.biojava.nbio.structure.align.ce.CeMain;
import org.biojava.nbio.structure.align.model.AFPChain;
import org.biojava.nbio.structure.align.tmalign.TmAlign;
import org.biojava.nbio.structure.align.tmalign.TmAlignParameters;
import org.junit.Test;

/**
 * Test the {@link SubunitCluster} merge and divide methods, one test specific
 * for each method.
 *
 * @author Aleix Lafita
 *
 */
public class TestSubunitCluster {

	/**
	 * Test {@link SubunitCluster#mergeIdentical(SubunitCluster)}.
	 */
	@Test
	public void testMergeIdentical() {

		// Create an Atom Array of poly-alanine
		Atom[] reprAtoms = mockAtomArray(10, "ALA", -1, null);

		// Create two identical SubunitCluster
		SubunitCluster sc1 = new SubunitCluster(new Subunit(reprAtoms,
				"subunit 1", null, null));
		SubunitCluster sc2 = new SubunitCluster(new Subunit(reprAtoms,
				"subunit 2", null, null));

		boolean merged = sc1.mergeIdentical(sc2);

		// Merged have to be true, and the merged SubunitCluster is sc1
		assertTrue(merged);
		assertEquals(2, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(10, sc1.length());

		// Create an Atom Array of poly-glycine
		Atom[] reprAtoms2 = mockAtomArray(10, "GLY", -1, null);

		SubunitCluster sc3 = new SubunitCluster(new Subunit(reprAtoms2,
				"subunit 1", null, null));

		merged = sc1.mergeIdentical(sc3);

		// Merged have to be false, and Clusters result inmodified
		assertFalse(merged);
		assertEquals(2, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(10, sc1.length());

	}

	@Test
	public void testMergeIdenticalByEntityId() {

		// Create 2 Atom Arrays, with same entity id
		Structure structure = mockStructure();
		Atom[] reprAtoms1 = getAtomArray(structure.getChain("A"));
		Atom[] reprAtoms2 = getAtomArray(structure.getChain("B"));

		// Create two SubunitCluster with same entity id
		SubunitCluster sc1 = new SubunitCluster(new Subunit(reprAtoms1,
				"A", null, structure));
		SubunitCluster sc2 = new SubunitCluster(new Subunit(reprAtoms2,
				"B", null, structure));

		boolean merged = sc1.mergeIdenticalByEntityId(sc2);

		// Merged have to be true, and the merged SubunitCluster is sc1
		assertTrue(merged);
		assertEquals(2, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(9, sc1.length());

		// Create an Atom Array of poly-glycine with a different entity id
		Atom[] reprAtoms3 = getAtomArray(structure.getChain("C"));

		SubunitCluster sc3 = new SubunitCluster(new Subunit(reprAtoms3,
				"C", null, structure));

		merged = sc1.mergeIdenticalByEntityId(sc3);

		// Merged have to be false, and Clusters result unmodified
		assertFalse(merged);
		assertEquals(2, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(9, sc1.length());

	}

	/**
	 * Test {@link SubunitCluster#mergeSequence(SubunitCluster, SubunitClustererParameters)}
	 *
	 * @throws CompoundNotFoundException
	 */
	@Test
	public void testMergeSequence() throws CompoundNotFoundException {

		// Create an Atom Array of poly-alanine
		Atom[] reprAtoms = mockAtomArray(100, "ALA", -1, null);

		// Create two identical SubunitCluster
		SubunitCluster sc1 = new SubunitCluster(new Subunit(reprAtoms,
				"subunit 1", null, null));
		SubunitCluster sc2 = new SubunitCluster(new Subunit(reprAtoms,
				"subunit 2", null, null));
		SubunitClustererParameters clustererParameters = new SubunitClustererParameters();
		clustererParameters.setSequenceIdentityThreshold(0.9);
		clustererParameters.setSequenceCoverageThreshold(0.9);
		boolean merged = sc1.mergeSequence(sc2, clustererParameters);

		// Merged have to be true, and the merged SubunitCluster is sc1
		assertTrue(merged);
		assertEquals(2, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(100, sc1.length());

		// Create an Atom Array of poly-glycine
		Atom[] reprAtoms2 = mockAtomArray(100, "GLY", -1, null);

		SubunitCluster sc3 = new SubunitCluster(new Subunit(reprAtoms2,
				"subunit 3", null, null));

		merged = sc1.mergeSequence(sc3,clustererParameters);

		// Merged have to be false, and Clusters result inmodified
		assertFalse(merged);
		assertEquals(2, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(100, sc1.length());

		// Create an Atom Array of 9 glycine and 91 alanine
		Atom[] reprAtoms3 = mockAtomArray(9, "GLY", 91, "ALA");

		SubunitCluster sc4 = new SubunitCluster(new Subunit(reprAtoms3,
				"subunit 4", null, null));

		merged = sc1.mergeSequence(sc4, clustererParameters);

		// Merged have to be true, and the merged SubunitCluster is sc1
		assertTrue(merged);
		assertEquals(3, sc1.size());
		assertEquals(1, sc2.size());
		assertEquals(91, sc1.length());

	}

	/**
	 * Test
	 * {@link SubunitCluster#mergeStructure(SubunitCluster, SubunitClustererParameters)}
	 *
	 * @throws StructureException
	 * @throws IOException
	 */
	@Test
	public void testMergeStructure() throws StructureException, IOException {

		Structure s = StructureIO.getStructure("4hhb");

		// Create one SubunitCluster for each chain
		SubunitCluster sc1 = new SubunitCluster(
				new Subunit(StructureTools.getRepresentativeAtomArray(s
						.getChainByIndex(0)), "chain 0", null, s));
		SubunitCluster sc2 = new SubunitCluster(
				new Subunit(StructureTools.getRepresentativeAtomArray(s
						.getChainByIndex(1)), "chain 1", null, s));
		SubunitCluster sc3 = new SubunitCluster(
				new Subunit(StructureTools.getRepresentativeAtomArray(s
						.getChainByIndex(2)), "chain 2", null, s));
		SubunitCluster sc4 = new SubunitCluster(
				new Subunit(StructureTools.getRepresentativeAtomArray(s
						.getChainByIndex(3)), "chain 3", null, s));

		// Clusters 1 and 3 and 2 and 4 are identical
		SubunitClustererParameters clustererParameters = new SubunitClustererParameters();
		clustererParameters.setRMSDThreshold(3.0);
		clustererParameters.setStructureCoverageThreshold(0.9);

		boolean merged13 = sc1.mergeStructure(sc3,clustererParameters);
		boolean merged24 = sc2.mergeStructure(sc4,clustererParameters);

		// Merged have to be true, and the merged SubunitCluster is sc1
		assertTrue(merged13);
		assertTrue(merged24);
		assertEquals(2, sc1.size());
		assertEquals(2, sc2.size());
		assertEquals(141, sc1.length());
		assertEquals(146, sc2.length());
		assertEquals(sc1.getAlignedAtomsSubunit(0).length,
				sc1.getAlignedAtomsSubunit(1).length);
		assertEquals(sc2.getAlignedAtomsSubunit(0).length,
				sc2.getAlignedAtomsSubunit(1).length);

		// Now test for pseudosymmetry
		boolean merged = sc1.mergeStructure(sc2, clustererParameters);

		assertTrue(merged);
		assertEquals(4, sc1.size());
		assertEquals(140, sc1.length(), 2);
		assertEquals(sc1.getAlignedAtomsSubunit(0).length,
				sc1.getAlignedAtomsSubunit(2).length);

	}

	/**
	 * Test {@link SubunitCluster#divideInternally(SubunitClustererParameters)}
	 *
	 * @throws StructureException
	 * @throws IOException
	 */
	@Test
	public void testDivideInternally() throws StructureException, IOException {

		Structure s = StructureIO.getStructure("4e3e");

		// Create a SubunitCluster for the chain
		SubunitCluster sc1 = new SubunitCluster(
				new Subunit(StructureTools.getRepresentativeAtomArray(s
						.getChainByIndex(0)), "chain 0", null, s));

		SubunitClustererParameters clustererParameters = new SubunitClustererParameters();
		clustererParameters.setStructureCoverageThreshold(0.8);
		clustererParameters.setRMSDThreshold(3.0);
		clustererParameters.setMinimumSequenceLength(20);

		// Clusters should be merged by identity
		boolean divided = sc1.divideInternally(clustererParameters);

		// Divided has to be true, and Subunit length shorter than half
		assertTrue(divided);
		assertEquals(2, sc1.size());
		assertTrue(sc1.length() < 178);
		assertEquals(sc1.getAlignedAtomsSubunit(0).length,
				sc1.getAlignedAtomsSubunit(1).length);
	}

	/**
	 * Create a mock atom array, with size1 residues of type1, followed by size2 residues of type2.
	 *
	 * @param size1 the number of residues of type1 to add
	 * @param type1 the 3 letter code of residue
	 * @param size2 the number of residues of type2 to add, if -1 none are added
	 * @param type2 the 3 letter code of residue, if null none are added
	 * @return the mock atom array
	 */
	private Atom[] mockAtomArray(int size1, String type1, int size2, String type2) {

		List<Atom> atoms = new ArrayList<>(size1 + size2);
		for (int i = 0; i < size1; i++) {
			Group g = new AminoAcidImpl();
			g.setPDBName(type1);
			Atom a = new AtomImpl();
			a.setName(StructureTools.CA_ATOM_NAME);
			g.addAtom(a);
			atoms.add(a);
		}

		if (size2 >= 0 && type2 !=null) {
			for (int i = 0; i < size2; i++) {
				Group g = new AminoAcidImpl();
				g.setPDBName(type2);
				Atom a = new AtomImpl();
				a.setName(StructureTools.CA_ATOM_NAME);
				g.addAtom(a);
				atoms.add(a);
			}
		}
		return atoms.toArray(new Atom[0]);
	}

	/**
	 * Create a mock structure with 2 entities 1 (chains A, B) and 2 (chain C).
	 * @return a structure
	 */
	private Structure mockStructure() {
		Structure structure = new StructureImpl();
		EntityInfo entity1 = new EntityInfo();
		entity1.setMolId(1);
		EntityInfo entity2 = new EntityInfo();
		entity2.setMolId(2);
		structure.addEntityInfo(entity1);
		structure.addEntityInfo(entity2);

		Chain chainA = new ChainImpl();
		chainA.setId("A");
		Chain chainB = new ChainImpl();
		chainB.setId("B");
		entity1.addChain(chainA);
		entity1.addChain(chainB);
		Chain chainC = new ChainImpl();
		chainC.setId("C");
		entity2.addChain(chainC);

		structure.addChain(chainA);
		structure.addChain(chainB);
		structure.addChain(chainC);

		// entity 1: chain A 10 observed residues, chain B 9 observed residues (first unobserved)
		List<Group> aGroups = getGroupList(10, "ALA", chainA);
		chainA.setAtomGroups(new ArrayList<>(aGroups));
		chainA.setSeqResGroups(aGroups);
		chainA.setEntityInfo(entity1);

		List<Group> bGroups = getGroupList(10, "ALA", chainB);
		chainB.setAtomGroups(new ArrayList<>(bGroups.subList(1,10)));
		chainB.setSeqResGroups(bGroups);
		chainB.setEntityInfo(entity1);

		List<Group> cGroups = getGroupList(20, "GLY", chainC);
		chainC.setAtomGroups(new ArrayList<>(cGroups));
		chainC.setSeqResGroups(cGroups);
		chainC.setEntityInfo(entity2);

		return structure;
	}

	private List<Group> getGroupList(int size, String type, Chain chain) {
		List<Group> list = new ArrayList<>();
		for (int i=0;i<size;i++) {
			Group g = new AminoAcidImpl();
			g.setPDBName(type);
			g.setResidueNumber(new ResidueNumber(chain.getId(), i+1, null));
			chain.addGroup(g);
			Atom a = new AtomImpl();
			a.setName(StructureTools.CA_ATOM_NAME);
			g.addAtom(a);
			list.add(g);
		}
		return list;
	}

	/**
	 * With {@link SubunitClustererParameters#setUseEntityIdForStructureComparison(boolean)},
	 * two chains of the same entity are compared by superposing the residues the
	 * entity matches, without a structure alignment: the alignment algorithm is
	 * set to one that does not exist, so running it would throw.
	 */
	@Test
	public void testMergeStructureSuperposesSameEntity() throws StructureException {
		Structure structure = mockStructureWithCoordinates();
		SubunitClustererParameters params = entityComparisonParameters();

		SubunitCluster sc1 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("A")), "A", null, structure));
		Atom[] atomsB = getAtomArray(structure.getChain("B"));
		double[] firstB = atomsB[0].getCoords();
		SubunitCluster sc2 = new SubunitCluster(new Subunit(atomsB, "B", null, structure));

		assertTrue(sc1.mergeStructure(sc2, params));
		// the superposition must not move the atoms of the structure
		assertArrayEquals(firstB, atomsB[0].getCoords(), 0);
		assertEquals(2, sc1.size());
		// chain B misses the first residue of the entity
		assertEquals(39, sc1.length());
		assertEquals(SubunitClustererMethod.STRUCTURE, sc1.getClustererMethod());
	}

	/**
	 * Chains of the same entity whose superposed structures differ are not merged,
	 * and no structure alignment is tried instead.
	 */
	@Test
	public void testMergeStructureKeepsApartDifferentConformationsOfSameEntity() throws StructureException {
		Structure structure = mockStructureWithCoordinates();
		SubunitClustererParameters params = entityComparisonParameters();

		SubunitCluster sc1 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("A")), "A", null, structure));
		SubunitCluster sc3 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("C")), "C", null, structure));

		assertFalse(sc1.mergeStructure(sc3, params));
		assertEquals(1, sc1.size());
		assertEquals(40, sc1.length());
	}

	/**
	 * Chains of different entities are still compared with the structure
	 * alignment algorithm.
	 */
	@Test(expected = StructureException.class)
	public void testMergeStructureAlignsDifferentEntities() throws StructureException {
		Structure structure = mockStructureWithCoordinates();
		SubunitClustererParameters params = entityComparisonParameters();

		SubunitCluster sc1 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("A")), "A", null, structure));
		SubunitCluster sc4 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("D")), "D", null, structure));

		sc1.mergeStructure(sc4, params);
	}

	/**
	 * With {@link SubunitClustererParameters#setUseEntityIdForStructureComparison(boolean)},
	 * the clusterer merges the subunits of each entity before aligning anything,
	 * so subunits of different entities are aligned once per pair of clusters,
	 * not once per subunit.
	 */
	@Test
	public void testClustererAlignsOnlyClustersOfDifferentEntities() throws StructureException {
		Structure structure = new StructureImpl();
		EntityInfo entity1 = new EntityInfo();
		entity1.setMolId(1);
		EntityInfo entity2 = new EntityInfo();
		entity2.setMolId(2);
		structure.addEntityInfo(entity1);
		structure.addEntityInfo(entity2);
		double[][] trace1 = randomWalk(40, new Random(1));
		double[][] trace2 = randomWalk(40, new Random(2));
		// chains of the two entities alternate
		String[] ids = { "A", "D", "B", "E", "C", "F" };
		List<Subunit> subunits = new ArrayList<>();
		for (int i = 0; i < ids.length; i++) {
			addChain(structure, i % 2 == 0 ? entity1 : entity2, ids[i], i % 2 == 0 ? trace1 : trace2, 0);
			subunits.add(new Subunit(getAtomArray(structure.getChain(ids[i])), ids[i], null, structure));
		}

		StructureAlignmentFactory.addAlgorithm(new CountingCe());
		SubunitClustererParameters params = entityComparisonParameters();
		params.setClustererMethod(SubunitClustererMethod.STRUCTURE);
		params.setSuperpositionAlgorithm(CountingCe.NAME);
		CountingCe.calls = 0;

		List<SubunitCluster> clusters = SubunitClusterer.cluster(subunits, params).getClusters();

		assertEquals(2, clusters.size());
		assertEquals(3, clusters.get(0).size());
		assertEquals(3, clusters.get(1).size());
		assertEquals(1, CountingCe.calls);
	}

	/**
	 * TM-align runs its fast search unless the parameters ask to optimize the
	 * alignment.
	 */
	@Test
	public void testMergeStructureRunsFastTmAlignUnlessOptimizing() throws StructureException {
		Structure structure = mockStructureWithCoordinates();
		StructureAlignmentFactory.addAlgorithm(new RecordingTmAlign());
		SubunitClustererParameters params = entityComparisonParameters();
		params.setSuperpositionAlgorithm(RecordingTmAlign.NAME);

		for (boolean optimize : new boolean[] { false, true }) {
			params.setOptimizeAlignment(optimize);
			RecordingTmAlign.fast = null;
			SubunitCluster sc1 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("A")), "A", null, structure));
			SubunitCluster sc4 = new SubunitCluster(new Subunit(getAtomArray(structure.getChain("D")), "D", null, structure));

			assertTrue(sc1.mergeStructure(sc4, params));
			assertEquals(!optimize, RecordingTmAlign.fast);
		}
	}

	/** TM-align that records whether it was asked for the fast search. */
	public static class RecordingTmAlign extends TmAlign {
		static final String NAME = "RecordingTM-align";
		static Boolean fast;

		@Override
		public AFPChain align(Atom[] ca1, Atom[] ca2, Object param) throws StructureException {
			fast = ((TmAlignParameters) param).getFast();
			return super.align(ca1, ca2, param);
		}

		@Override
		public String getAlgorithmName() {
			return NAME;
		}
	}

	/** CE that counts its alignments. */
	public static class CountingCe extends CeMain {
		static final String NAME = "CountingCE";
		static int calls;

		@Override
		public AFPChain align(Atom[] ca1, Atom[] ca2, Object param) throws StructureException {
			calls++;
			return super.align(ca1, ca2, param);
		}

		@Override
		public String getAlgorithmName() {
			return NAME;
		}
	}

	private SubunitClustererParameters entityComparisonParameters() {
		SubunitClustererParameters params = new SubunitClustererParameters();
		params.setUseEntityIdForStructureComparison(true);
		params.setSuperpositionAlgorithm("no such algorithm");
		params.setUseTMScore(true);
		params.setTMThreshold(0.5);
		params.setUseRMSD(false);
		params.setUseStructureCoverage(false);
		return params;
	}

	/**
	 * A mock structure with 40-residue chains: A, B and C belong to entity 1
	 * and D to entity 2. B is A moved rigidly, without its first residue.
	 * C is an unrelated random walk. D has A's coordinates.
	 */
	private Structure mockStructureWithCoordinates() {
		Structure structure = new StructureImpl();
		EntityInfo entity1 = new EntityInfo();
		entity1.setMolId(1);
		EntityInfo entity2 = new EntityInfo();
		entity2.setMolId(2);
		structure.addEntityInfo(entity1);
		structure.addEntityInfo(entity2);

		double[][] trace = randomWalk(40, new Random(1));
		double[][] moved = new double[40][];
		double c = Math.cos(1.0), s = Math.sin(1.0);
		for (int i = 0; i < 40; i++) {
			double[] p = trace[i];
			moved[i] = new double[] { c * p[0] - s * p[1] + 10, s * p[0] + c * p[1] - 5, p[2] + 3 };
		}

		addChain(structure, entity1, "A", trace, 0);
		addChain(structure, entity1, "B", moved, 1);
		addChain(structure, entity1, "C", randomWalk(40, new Random(2)), 0);
		addChain(structure, entity2, "D", trace, 0);
		return structure;
	}

	private void addChain(Structure structure, EntityInfo entity, String id, double[][] coords, int firstObserved) {
		Chain chain = new ChainImpl();
		chain.setId(id);
		entity.addChain(chain);
		structure.addChain(chain);
		List<Group> groups = getGroupList(coords.length, "ALA", chain);
		for (int i = 0; i < coords.length; i++)
			groups.get(i).getAtom(StructureTools.CA_ATOM_NAME).setCoords(coords[i]);
		chain.setAtomGroups(new ArrayList<>(groups.subList(firstObserved, groups.size())));
		chain.setSeqResGroups(groups);
		chain.setEntityInfo(entity);
	}

	private static double[][] randomWalk(int n, Random random) {
		double[][] trace = new double[n][3];
		for (int i = 1; i < n; i++) {
			double x = random.nextGaussian(), y = random.nextGaussian(), z = random.nextGaussian();
			double scale = 3.8 / Math.sqrt(x * x + y * y + z * z);
			trace[i][0] = trace[i - 1][0] + x * scale;
			trace[i][1] = trace[i - 1][1] + y * scale;
			trace[i][2] = trace[i - 1][2] + z * scale;
		}
		return trace;
	}

	private Atom[] getAtomArray(Chain chain) {
		Atom[] atoms = new Atom[chain.getAtomGroups().size()];
		for (int i = 0; i<chain.getAtomGroups().size(); i++) {
			atoms[i] = chain.getAtomGroups().get(i).getAtom(StructureTools.CA_ATOM_NAME);
		}
		return atoms;
	}
}
