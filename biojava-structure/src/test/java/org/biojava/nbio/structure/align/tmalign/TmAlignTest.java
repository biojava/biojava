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
package org.biojava.nbio.structure.align.tmalign;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.io.InputStream;
import java.util.Arrays;
import java.util.zip.GZIPInputStream;

import org.biojava.nbio.structure.Atom;
import org.biojava.nbio.structure.Calc;
import org.biojava.nbio.structure.Structure;
import org.biojava.nbio.structure.StructureException;
import org.biojava.nbio.structure.StructureTools;
import org.biojava.nbio.structure.align.StructureAlignment;
import org.biojava.nbio.structure.align.StructureAlignmentFactory;
import org.biojava.nbio.structure.align.model.AFPChain;
import org.biojava.nbio.structure.align.xml.AFPChainXMLConverter;
import org.biojava.nbio.structure.align.xml.AFPChainXMLParser;
import org.biojava.nbio.structure.io.PDBFileParser;
import org.junit.jupiter.api.Test;

/**
 * Tests the TM-align port against the output of the C++ TM-align program
 * (TMalign.cpp version 20220412) run on the same CA coordinates.
 */
public class TmAlignTest {

	/** TM-align prints TM-scores with 5 decimals */
	private static final double TM_TOL = 0.5e-5 + 1e-9;
	/** and RMSD with 2 */
	private static final double RMSD_TOL = 0.5e-2 + 1e-9;

	@Test
	public void testHemoglobinAlphaBeta() throws Exception {
		TmAlignResult r = align("/4hhb.pdb.gz", "A", "/4hhb.pdb.gz", "B", new TmAlignParameters());

		assertEquals(141, r.getLength1());
		assertEquals(146, r.getLength2());
		assertEquals(139, r.getAlignedLength());
		assertEquals(1.41, r.getRmsd(), RMSD_TOL);
		assertEquals(60, r.getIdenticalCount()); // Seq_ID 0.432 = 60/139
		assertEquals(0.90417, r.getTmScore1(), TM_TOL);
		assertEquals(0.87557, r.getTmScore2(), TM_TOL);
		assertEquals(4.42, r.getD01(), 0.005);
		assertEquals(4.50, r.getD02(), 0.005);
		assertTrue(Double.isNaN(r.getTmScoreAverage()));
		assertEquals(
				"VLSP-ADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFD-L----S-HGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTPAVHASLDKFLASVSTVLTSKYR",
				r.getAlignedSequence1());
		assertEquals(
				":::: :::::::::::::  :::::::::::::::::::::::::::: :    : ::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::",
				r.getAlignmentMarkers());
		assertEquals(
				"VHLTPEEKSAVTALWGKV--NVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKVKAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGKEFTPPVQAAYQKVVAGVANALAHKYH",
				r.getAlignedSequence2());

		assertArrayEquals(new double[] {0.3137689156, -1.3811814781, 1.9414015626},
				r.getTranslation(), 1e-9);
		double[][] u = r.getRotation();
		assertArrayEquals(new double[] {0.9989042875, 0.0261863680, -0.0387878649}, u[0], 1e-9);
		assertArrayEquals(new double[] {0.0263773154, -0.9996422898, 0.0044192322}, u[1], 1e-9);
		assertArrayEquals(new double[] {-0.0386582664, -0.0054375097, -0.9992376954}, u[2], 1e-9);
	}

	/** Two unrelated proteins: a low score found by the heuristic search */
	@Test
	public void testUnrelatedProteins() throws Exception {
		TmAlignResult r = align("/3cdl.pdb", "A", "/3cfy.pdb", "A", new TmAlignParameters());

		assertEquals(187, r.getLength1());
		assertEquals(130, r.getLength2());
		assertEquals(71, r.getAlignedLength());
		assertEquals(4.08, r.getRmsd(), RMSD_TOL);
		assertEquals(0.27599, r.getTmScore1(), TM_TOL);
		assertEquals(0.36746, r.getTmScore2(), TM_TOL);
		assertEquals(
				"LTDQKRESIVQAAIAEFGDRGFEITSMDRIAARAEVSKRTVYNHFPSKEELFAEMLQRLWNCAEVVYRPLVSLREQLLELLWGKMRNLTDSSFLD-----------------LARVVVGATIHSPERAQVWL---EETFSAWIRAAQKDGRLKPV---------------------DPGFAATQMHALLKSFAFWPQVTFN----------------AALLTPQEQSNVVESALNMFLGWYE--IP",
				r.getAlignedSequence1());
		assertEquals(
				"                                                                       :  : :  ::  ::.:......                   ..  .                  ::::::::.                                ..:::: :: : ::  :  ::::.                 :::::::::::::::::::::::::  :.",
				r.getAlignmentMarkers());
		assertEquals(
				"-----------------------------------------------------------------------L--R-P--RV--LLVEDSTSLA--ILYKQYVKDEPYDIFHVET--G---------------RDAIQFIERSKP-----------QLIILDLKLPDMSGEDVLDWINQNDIP-TS-V-II--A--TAHGS-VDLAVNLIQKGAEDFLEKPINADRLKTSVALHLKRAKLEDLVEGH",
				r.getAlignedSequence2());
	}

	@Test
	public void testSmallProteins() throws Exception {
		TmAlignResult r = align("/2gox.pdb", "B", "/2pos.pdb", "A", new TmAlignParameters());

		assertEquals(49, r.getAlignedLength());
		assertEquals(3.27, r.getRmsd(), RMSD_TOL);
		assertEquals(0.44324, r.getTmScore1(), TM_TOL);
		assertEquals(0.34946, r.getTmScore2(), TM_TOL);
		assertEquals("TD--------ATIKKEQ-KL-------------------IQA-QNL-VRE--FEKT-H-TVSAHRKAQKAVNLVSFEYKV---------K-KMVL-QERIDNVLKQGLVR",
				r.getAlignedSequence1());
		assertEquals("--WEETKECAFT--EFFKL-APLASNPALSVCQDASGWQML-PPA-GYPTPEQLKLMCGTAECFTLIDAIKALNP--NDCILVFGDVRLNVK-KLVTEFEPSC--F----",
				r.getAlignedSequence2());
	}

	/** Chains of 20 residues, where d0 is fixed at 0.5 */
	@Test
	public void testShortChains() throws Exception {
		Atom[] ca1 = Arrays.copyOf(loadCa("/4hhb.pdb.gz", "A"), 20);
		Atom[] ca2 = Arrays.copyOf(loadCa("/4hhb.pdb.gz", "B"), 20);
		TmAlignResult r = new TmAlign().alignAndGetResult(ca1, ca2);

		assertEquals(16, r.getAlignedLength());
		assertEquals(0.47, r.getRmsd(), RMSD_TOL);
		assertEquals(0.46362, r.getTmScore1(), TM_TOL);
		assertEquals(0.46362, r.getTmScore2(), TM_TOL);
		assertEquals(0.5, r.getD01(), 1e-12);
		assertEquals(0.5, r.getD02(), 1e-12);
		assertEquals("V--LSPADKTNVKAAWGKVGAH--", r.getAlignedSequence1());
		assertEquals("   ::::::::::::::::     ", r.getAlignmentMarkers());
		assertEquals("-VHLTPEEKSAVTALWGKV---NV", r.getAlignedSequence2());
	}

	@Test
	public void testFastMode() throws Exception {
		TmAlignParameters params = new TmAlignParameters();
		params.setFast(true);
		TmAlignResult r = align("/3cdl.pdb", "A", "/3cfy.pdb", "A", params);

		assertEquals(73, r.getAlignedLength());
		assertEquals(4.77, r.getRmsd(), RMSD_TOL);
		assertEquals(0.25664, r.getTmScore1(), TM_TOL);
		assertEquals(0.33359, r.getTmScore2(), TM_TOL);
		assertArrayEquals(new double[] {10.9470247909, 34.8469449920, 74.6154394048},
				r.getTranslation(), 1e-9);
	}

	/** TM-align's -a T -u 150 -d 4 */
	@Test
	public void testExtraNormalizations() throws Exception {
		TmAlignParameters params = new TmAlignParameters();
		params.setNormalizeByAverageLength(true);
		params.setNormalizationLength(150.0);
		params.setD0(4.0);
		TmAlignResult r = align("/4hhb.pdb.gz", "A", "/4hhb.pdb.gz", "B", params);

		assertEquals(0.90417, r.getTmScore1(), TM_TOL);
		assertEquals(0.87557, r.getTmScore2(), TM_TOL);
		assertEquals(0.88964, r.getTmScoreAverage(), TM_TOL);
		assertEquals(4.46, r.getD0Average(), 0.005);
		assertEquals(0.85395, r.getTmScoreUserLength(), TM_TOL);
		assertEquals(4.56, r.getD0UserLength(), 0.005);
		assertEquals(0.85924, r.getTmScoreUserD0(), TM_TOL);
		assertEquals(4.0, r.getD0Out(), 0);
		// with -d 4 the ':' cutoff is 4 A instead of 5 A
		assertEquals(
				":::: :::::::::::::  :::::::::::::::::::::::::::: :    : :::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::.::::::::::::::::::::::::::",
				r.getAlignmentMarkers());
	}

	@Test
	public void testFactory() throws StructureException {
		StructureAlignment algorithm = StructureAlignmentFactory.getAlgorithm(TmAlign.algorithmName);
		assertInstanceOf(TmAlign.class, algorithm);
	}

	/**
	 * The AFPChain holds the same alignment and scores, and its
	 * superposition moves ca2 onto ca1 (the inverse of TM-align's).
	 */
	@Test
	public void testAFPChain() throws Exception {
		Atom[] ca1 = loadCa("/3cdl.pdb", "A");
		Atom[] ca2 = loadCa("/3cfy.pdb", "A");
		double[] firstCa2 = ca2[0].getCoords();

		TmAlign tmAlign = new TmAlign();
		TmAlignResult r = tmAlign.alignAndGetResult(ca1, ca2);
		AFPChain afpChain = tmAlign.align(ca1, ca2);

		assertArrayEquals(firstCa2, ca2[0].getCoords(), 0, "input atoms were modified");
		assertEquals(TmAlign.algorithmName, afpChain.getAlgorithmName());
		assertEquals(r.getTmScore2(), afpChain.getTMScore(), 0);
		assertEquals(r.getRmsd(), afpChain.getTotalRmsdOpt(), 0);
		assertEquals(r.getAlignedLength(), afpChain.getOptLength());
		assertEquals(r.getAlignedLength(), afpChain.getNrEQR());
		assertEquals(1, afpChain.getBlockNum());
		assertArrayEquals(r.getAligned1(), afpChain.getOptAln()[0][0]);
		assertArrayEquals(r.getAligned2(), afpChain.getOptAln()[0][1]);
		assertEquals(r.getSequenceIdentity(), afpChain.getIdentity(), 0);

		// moving ca2 with the AFPChain's superposition gives the same pair
		// distances as moving ca1 with TM-align's
		double[] t = r.getTranslation();
		double[][] u = r.getRotation();
		int[] a1 = r.getAligned1();
		int[] a2 = r.getAligned2();
		for (int k = 0; k < a1.length; k++) {
			double[] x = ca1[a1[k]].getCoords();
			double[] y = ca2[a2[k]].getCoords();
			double[] ux = new double[3];
			for (int i = 0; i < 3; i++)
				ux[i] = t[i] + u[i][0] * x[0] + u[i][1] * x[1] + u[i][2] * x[2];
			double expected = Math.sqrt(sq(ux[0] - y[0]) + sq(ux[1] - y[1]) + sq(ux[2] - y[2]));

			Atom moved = (Atom) ca2[a2[k]].clone();
			Calc.rotate(moved, afpChain.getBlockRotationMatrix()[0]);
			Calc.shift(moved, afpChain.getBlockShiftVector()[0]);
			assertEquals(expected, Calc.getDistance(ca1[a1[k]], moved), 1e-6);
		}

		// the AFPChain works with the existing output and XML code
		assertNotNull(afpChain.toFatcat(ca1, ca2));
		assertNotNull(afpChain.toCE(ca1, ca2));
		String xml = AFPChainXMLConverter.toXML(afpChain, ca1, ca2);
		AFPChain parsed = AFPChainXMLParser.fromXML(xml, ca1, StructureTools.cloneAtomArray(ca2));
		assertEquals(afpChain.getOptLength(), parsed.getOptLength());
		assertEquals(afpChain.getTMScore(), parsed.getTMScore(), 1e-2);
	}

	@Test
	public void testTooShort() throws Exception {
		Atom[] ca = loadCa("/4hhb.pdb.gz", "A");
		assertThrows(IllegalArgumentException.class,
				() -> new TmAlign().align(Arrays.copyOf(ca, 2), ca));
	}

	private static double sq(double x) {
		return x * x;
	}

	private static TmAlignResult align(String file1, String chain1, String file2, String chain2,
			TmAlignParameters params) throws IOException {
		TmAlign tmAlign = new TmAlign();
		tmAlign.setParameters(params);
		return tmAlign.alignAndGetResult(loadCa(file1, chain1), loadCa(file2, chain2));
	}

	private static Atom[] loadCa(String resource, String chain) throws IOException {
		try (InputStream raw = TmAlignTest.class.getResourceAsStream(resource)) {
			assertNotNull(raw, resource);
			InputStream in = resource.endsWith(".gz") ? new GZIPInputStream(raw) : raw;
			Structure s = new PDBFileParser().parsePDBFile(in);
			return StructureTools.getRepresentativeAtomArray(s.getPolyChainByPDB(chain));
		}
	}
}
