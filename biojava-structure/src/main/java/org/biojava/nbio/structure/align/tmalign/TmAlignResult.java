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

/**
 * The result of a {@link TmAlignCalculator} alignment: the same values the
 * TM-align program prints.
 * <p>
 * Chain 1 is the chain that is superposed onto chain 2:
 * {@code u*x + t} moves a point x of chain 1 onto chain 2.
 * <p>
 * Optional scores that were not requested in the
 * {@link TmAlignParameters} are {@link Double#NaN}.
 *
 * @since 7.4.1
 */
public final class TmAlignResult {

	private final int length1, length2;
	private final int[] aligned1, aligned2;
	private final double rmsd;
	private final int nIdentical;
	private final double tmScore1, d01;
	private final double tmScore2, d02;
	private final double tmScoreAverage, d0Average;
	private final double tmScoreUser, d0User;
	private final double tmScoreScaled, d0Out;
	private final double[] translation;
	private final double[][] rotation;
	private final String alignedSeq1, alignmentMarkers, alignedSeq2;

	TmAlignResult(int length1, int length2, int[] aligned1, int[] aligned2, double rmsd,
			int nIdentical, double tmScore1, double d01, double tmScore2, double d02,
			double tmScoreAverage, double d0Average, double tmScoreUser, double d0User,
			double tmScoreScaled, double d0Out, double[] translation, double[][] rotation,
			String alignedSeq1, String alignmentMarkers, String alignedSeq2) {
		this.length1 = length1;
		this.length2 = length2;
		this.aligned1 = aligned1;
		this.aligned2 = aligned2;
		this.rmsd = rmsd;
		this.nIdentical = nIdentical;
		this.tmScore1 = tmScore1;
		this.d01 = d01;
		this.tmScore2 = tmScore2;
		this.d02 = d02;
		this.tmScoreAverage = tmScoreAverage;
		this.d0Average = d0Average;
		this.tmScoreUser = tmScoreUser;
		this.d0User = d0User;
		this.tmScoreScaled = tmScoreScaled;
		this.d0Out = d0Out;
		this.translation = translation.clone();
		this.rotation = new double[][] {rotation[0].clone(), rotation[1].clone(), rotation[2].clone()};
		this.alignedSeq1 = alignedSeq1;
		this.alignmentMarkers = alignmentMarkers;
		this.alignedSeq2 = alignedSeq2;
	}

	/** Result for chains with no aligned residues */
	static TmAlignResult empty(int length1, int length2) {
		double[][] identity = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
		return new TmAlignResult(length1, length2, new int[0], new int[0], Double.NaN, 0,
				0, Double.NaN, 0, Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN,
				Double.NaN, 5.0, new double[3], identity, "", "", "");
	}

	/** @return the number of residues of chain 1 */
	public int getLength1() {
		return length1;
	}

	/** @return the number of residues of chain 2 */
	public int getLength2() {
		return length2;
	}

	/**
	 * @return the number of aligned residue pairs (TM-align's "Aligned
	 *         length"; pairs further apart than its distance cutoff are
	 *         not counted as aligned)
	 */
	public int getAlignedLength() {
		return aligned1.length;
	}

	/** @return indices in chain 1 of the aligned residues, in order */
	public int[] getAligned1() {
		return aligned1.clone();
	}

	/** @return indices in chain 2 of the aligned residues, in order */
	public int[] getAligned2() {
		return aligned2.clone();
	}

	/** @return the RMSD of the aligned residues after optimal superposition */
	public double getRmsd() {
		return rmsd;
	}

	/** @return the number of aligned pairs with the same residue type */
	public int getIdenticalCount() {
		return nIdentical;
	}

	/** @return identical pairs divided by aligned pairs (TM-align's Seq_ID) */
	public double getSequenceIdentity() {
		return aligned1.length > 0 ? (double) nIdentical / aligned1.length : 0;
	}

	/** @return the TM-score normalized by the length of chain 1 */
	public double getTmScore1() {
		return tmScore1;
	}

	/** @return the d0 used for {@link #getTmScore1()} */
	public double getD01() {
		return d01;
	}

	/** @return the TM-score normalized by the length of chain 2 */
	public double getTmScore2() {
		return tmScore2;
	}

	/** @return the d0 used for {@link #getTmScore2()} */
	public double getD02() {
		return d02;
	}

	/**
	 * @return the TM-score normalized by the average length of the chains,
	 *         or NaN if not requested
	 */
	public double getTmScoreAverage() {
		return tmScoreAverage;
	}

	/** @return the d0 used for {@link #getTmScoreAverage()}, or NaN */
	public double getD0Average() {
		return d0Average;
	}

	/**
	 * @return the TM-score normalized by the user-given length, or NaN if
	 *         not requested
	 */
	public double getTmScoreUserLength() {
		return tmScoreUser;
	}

	/** @return the d0 used for {@link #getTmScoreUserLength()}, or NaN */
	public double getD0UserLength() {
		return d0User;
	}

	/**
	 * @return the TM-score with the user-given d0, normalized by the length
	 *         of chain 2, or NaN if not requested
	 */
	public double getTmScoreUserD0() {
		return tmScoreScaled;
	}

	/**
	 * @return the distance cutoff for ':' in {@link #getAlignmentMarkers()}:
	 *         the user-given d0, or 5 A
	 */
	public double getD0Out() {
		return d0Out;
	}

	/**
	 * @return the translation t of the superposition of chain 1 onto chain 2
	 *         ({@code u*x + t})
	 */
	public double[] getTranslation() {
		return translation.clone();
	}

	/**
	 * @return the rotation u of the superposition of chain 1 onto chain 2
	 *         ({@code u*x + t}), as u[row][column]
	 */
	public double[][] getRotation() {
		return new double[][] {rotation[0].clone(), rotation[1].clone(), rotation[2].clone()};
	}

	/** @return chain 1's sequence in the alignment, with '-' for gaps */
	public String getAlignedSequence1() {
		return alignedSeq1;
	}

	/**
	 * @return the line between the aligned sequences: ':' for pairs closer
	 *         than {@link #getD0Out()}, '.' for other aligned pairs, ' '
	 *         for gaps
	 */
	public String getAlignmentMarkers() {
		return alignmentMarkers;
	}

	/** @return chain 2's sequence in the alignment, with '-' for gaps */
	public String getAlignedSequence2() {
		return alignedSeq2;
	}

	@Override
	public String toString() {
		return String.format("TmAlignResult[L1=%d, L2=%d, Lali=%d, RMSD=%.2f, TM1=%.5f, TM2=%.5f]",
				length1, length2, getAlignedLength(), rmsd, tmScore1, tmScore2);
	}
}
