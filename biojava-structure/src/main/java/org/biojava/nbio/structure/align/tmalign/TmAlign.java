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

import javax.vecmath.Matrix3d;
import javax.vecmath.Matrix4d;
import javax.vecmath.Vector3d;

import org.biojava.nbio.structure.Atom;
import org.biojava.nbio.structure.Calc;
import org.biojava.nbio.structure.Group;
import org.biojava.nbio.structure.StructureException;
import org.biojava.nbio.structure.StructureTools;
import org.biojava.nbio.structure.align.AbstractStructureAlignment;
import org.biojava.nbio.structure.align.ce.ConfigStrucAligParams;
import org.biojava.nbio.structure.align.model.AFPChain;
import org.biojava.nbio.structure.align.util.AFPAlignmentDisplay;
import org.biojava.nbio.structure.align.util.AlignmentTools;
import org.biojava.nbio.structure.geometry.Matrices;
import org.biojava.nbio.structure.jama.Matrix;

/**
 * TM-align as a BioJava {@link org.biojava.nbio.structure.align.StructureAlignment}.
 * <p>
 * {@code align(ca1, ca2)} gives the same alignment as running
 * {@code TMalign ca1.pdb ca2.pdb}. The returned {@link AFPChain} follows the
 * BioJava convention: its rotation matrix and shift vector superpose ca2
 * onto ca1 (the inverse of the superposition TM-align prints).
 * {@link AFPChain#getTMScore()} is the TM-score normalized by the length of
 * ca2, TM-align's reference structure in that order. For both normalizations
 * and the other TM-align outputs, use {@link #alignAndGetResult} or
 * {@link TmAlignCalculator} directly.
 * <p>
 * Reference: Y Zhang, J Skolnick. TM-align: a protein structure alignment
 * algorithm based on the TM-score. Nucl Acids Res 33, 2302-9 (2005)
 *
 * @see TmAlignCalculator
 * @since 7.5.0
 */
public class TmAlign extends AbstractStructureAlignment {

	public static final String algorithmName = "TM-align";

	/** The version of TMalign.cpp that was ported */
	private static final String version = "20220412";

	private TmAlignParameters params;

	public TmAlign() {
		params = new TmAlignParameters();
	}

	@Override
	public AFPChain align(Atom[] ca1, Atom[] ca2) throws StructureException {
		return align(ca1, ca2, params);
	}

	@Override
	public AFPChain align(Atom[] ca1, Atom[] ca2, Object parameters) throws StructureException {
		TmAlignParameters p = checkParameters(parameters);
		long start = System.currentTimeMillis();
		TmAlignResult result = TmAlignCalculator.align(coordinates(ca1), coordinates(ca2),
				sequence(ca1), sequence(ca2), p);
		AFPChain afpChain = toAFPChain(result, ca1, ca2);
		afpChain.setCalculationTime(System.currentTimeMillis() - start);
		return afpChain;
	}

	/**
	 * Align with the default or previously set parameters and return the full
	 * TM-align result. Chain 1 is ca1 and chain 2 is ca2.
	 *
	 * @param ca1 representative atoms (CA) of the first structure
	 * @param ca2 representative atoms (CA) of the second structure
	 * @return the TM-align result
	 */
	public TmAlignResult alignAndGetResult(Atom[] ca1, Atom[] ca2) {
		return TmAlignCalculator.align(coordinates(ca1), coordinates(ca2), sequence(ca1),
				sequence(ca2), params);
	}

	private static TmAlignParameters checkParameters(Object parameters) {
		if (parameters == null)
			return new TmAlignParameters();
		if (!(parameters instanceof TmAlignParameters))
			throw new IllegalArgumentException("Parameter object is not of type TmAlignParameters, but "
					+ parameters.getClass().getName());
		return (TmAlignParameters) parameters;
	}

	/**
	 * Convert a TM-align result to an AFPChain with a single block, whose
	 * superposition moves ca2 onto ca1.
	 */
	static AFPChain toAFPChain(TmAlignResult result, Atom[] ca1, Atom[] ca2) {
		AFPChain afpChain = new AFPChain(algorithmName);
		afpChain.setVersion(version);
		afpChain.setCa1Length(ca1.length);
		afpChain.setCa2Length(ca2.length);
		setNames(afpChain, ca1, ca2);

		int n = result.getAlignedLength();
		int[][][] optAln = {{result.getAligned1(), result.getAligned2()}};
		int[] lens = {n};
		afpChain.setBlockNum(1);
		afpChain.setOptAln(optAln);
		afpChain.setOptLen(lens);
		afpChain.setOptLength(n);
		afpChain.setBlockSize(lens);
		afpChain.setBlockResList(optAln);
		afpChain.setBlockResSize(lens);
		afpChain.setBlockGap(AlignmentTools.calculateBlockGap(optAln));
		afpChain.setSequentialAlignment(true);

		// TM-align moves ca1 onto ca2 with u*x+t; BioJava moves ca2 onto ca1
		Matrix4d ca2ToCa1 = inverse(result.getRotation(), result.getTranslation());
		afpChain.setBlockRotationMatrix(new Matrix[] {Matrices.getRotationJAMA(ca2ToCa1)});
		afpChain.setBlockShiftVector(new Atom[] {Calc.getTranslationVector(ca2ToCa1)});

		double rmsd = result.getRmsd();
		afpChain.setTotalRmsdOpt(rmsd);
		afpChain.setTotalRmsdIni(rmsd);
		afpChain.setChainRmsd(rmsd);
		afpChain.setBlockRmsd(new double[] {rmsd});
		afpChain.setOptRmsd(new double[] {rmsd});

		double tmScore = result.getTmScore2();
		afpChain.setTMScore(tmScore);
		afpChain.setBlockScore(new double[] {tmScore});

		AFPAlignmentDisplay.getAlign(afpChain, ca1, ca2, true);
		// getAlign also counts the unaligned residues between aligned pairs;
		// report TM-align's identity over the aligned pairs instead
		afpChain.setIdentity(result.getSequenceIdentity());
		afpChain.setSimilarity(similarity(result, ca1, ca2));
		return afpChain;
	}

	/** The inverse of the transformation u*x+t */
	private static Matrix4d inverse(double[][] u, double[] t) {
		Matrix3d rot = new Matrix3d();
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++)
				rot.setElement(i, j, u[j][i]); // transpose
		Vector3d shift = new Vector3d(t);
		rot.transform(shift);
		shift.negate();
		return new Matrix4d(rot, shift, 1.0);
	}

	private static double similarity(TmAlignResult result, Atom[] ca1, Atom[] ca2) {
		int n = result.getAlignedLength();
		if (n == 0)
			return 0;
		int[] a1 = result.getAligned1();
		int[] a2 = result.getAligned2();
		int similar = 0;
		for (int i = 0; i < n; i++) {
			char c1 = oneLetter(ca1[a1[i]].getGroup());
			char c2 = oneLetter(ca2[a2[i]].getGroup());
			if (c1 == c2 || AFPAlignmentDisplay.aaScore(c1, c2) > 0)
				similar++;
		}
		return (double) similar / n;
	}

	private static void setNames(AFPChain afpChain, Atom[] ca1, Atom[] ca2) {
		if (ca1.length != 0 && ca1[0].getGroup() != null && ca1[0].getGroup().getChain() != null
				&& ca1[0].getGroup().getChain().getStructure() != null)
			afpChain.setName1(ca1[0].getGroup().getChain().getStructure().getName());
		if (ca2.length != 0 && ca2[0].getGroup() != null && ca2[0].getGroup().getChain() != null
				&& ca2[0].getGroup().getChain().getStructure() != null)
			afpChain.setName2(ca2[0].getGroup().getChain().getStructure().getName());
	}

	private static double[][] coordinates(Atom[] atoms) {
		double[][] x = new double[atoms.length][];
		for (int i = 0; i < atoms.length; i++)
			x[i] = atoms[i].getCoords();
		return x;
	}

	private static char[] sequence(Atom[] atoms) {
		char[] seq = new char[atoms.length];
		for (int i = 0; i < atoms.length; i++)
			seq[i] = oneLetter(atoms[i].getGroup());
		return seq;
	}

	private static char oneLetter(Group g) {
		if (g == null)
			return StructureTools.UNKNOWN_GROUP_LABEL;
		return Character.toUpperCase(StructureTools.get1LetterCode(g.getPDBName()));
	}

	@Override
	public String getAlgorithmName() {
		return algorithmName;
	}

	@Override
	public String getVersion() {
		return version;
	}

	@Override
	public ConfigStrucAligParams getParameters() {
		return params;
	}

	@Override
	public void setParameters(ConfigStrucAligParams parameters) {
		params = checkParameters(parameters);
	}
}
