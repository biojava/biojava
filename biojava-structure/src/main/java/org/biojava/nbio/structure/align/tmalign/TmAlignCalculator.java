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
 * ------------------------------------------------------------------------
 * This file is a Java port of the alignment algorithm of TM-align
 * (TMalign.cpp, version 20220412). The notice of the original program
 * follows.
 *
 * TM-align: sequence-independent structure alignment of monomer proteins by
 * TM-score superposition. Please report issues to zhanglab@zhanggroup.org
 *
 * References to cite:
 * Y Zhang, J Skolnick. Nucl Acids Res 33, 2302-9 (2005)
 *
 * DISCLAIMER:
 *  Permission to use, copy, modify, and distribute the Software for any
 *  purpose, with or without fee, is hereby granted, provided that the
 *  notices on the head, the reference information, and this copyright
 *  notice appear in all copies or substantial portions of the Software.
 *  It is provided "as is" without express or implied warranty.
 *
 * The fast mode (fTM-align) is described in:
 * R Dong, S Pan, Z Peng, Y Zhang, J Yang. Nucl Acids Res 46, W380-6 (2018)
 * ------------------------------------------------------------------------
 */
package org.biojava.nbio.structure.align.tmalign;

import javax.vecmath.Matrix4d;
import javax.vecmath.Point3d;

import org.biojava.nbio.structure.geometry.SuperPositionQCP;

/**
 * The TM-align structure alignment algorithm, working on plain coordinate
 * arrays.
 * <p>
 * This is a port of {@code TMalign_main} and the functions it calls from
 * TMalign.cpp. It covers the default algorithm, the fast mode
 * ({@code -fast}) and the extra TM-score normalizations ({@code -a},
 * {@code -u}, {@code -d}). It does not cover circular permutation, RNA,
 * user-supplied initial alignments or early termination.
 * <p>
 * As in the C++ program, chain 1 (x) is superposed onto chain 2 (y).
 * <p>
 * Superpositions use BioJava's {@link SuperPositionQCP} instead of TM-align's
 * own Kabsch routine. On a test set of 870 chain pairs both give the same
 * alignments and scores as the C++ program.
 * <p>
 * References:
 * <ul>
 * <li>Y Zhang, J Skolnick. TM-align: a protein structure alignment algorithm
 * based on the TM-score. Nucl Acids Res 33, 2302-9 (2005)</li>
 * <li>R Dong, S Pan, Z Peng, Y Zhang, J Yang. mTM-align: a server for fast
 * protein structure database search and multiple protein structure
 * alignment. Nucl Acids Res 46, W380-6 (2018) (fast mode)</li>
 * </ul>
 *
 * @since 7.4.1
 */
public final class TmAlignCalculator {

	// input
	private final double[][] xa, ya;
	private final char[] seqx, seqy;
	private final int xlen, ylen;
	private final boolean fastOpt;

	// scratch arrays, as in TMalign_main
	private final double[][] score;
	private final boolean[][] path;
	private final double[][] val;
	private final double[][] xtm, ytm, xt, r1, r2;

	// one instance per alignment: SuperPositionQCP is not thread-safe
	private final SuperPositionQCP qcp = new SuperPositionQCP(false);

	private TmAlignCalculator(double[][] x, double[][] y, char[] seqx, char[] seqy, boolean fast) {
		this.xa = x;
		this.ya = y;
		this.seqx = seqx;
		this.seqy = seqy;
		this.xlen = x.length;
		this.ylen = y.length;
		this.fastOpt = fast;
		int minlen = Math.min(xlen, ylen);
		score = new double[xlen + 1][ylen + 1];
		path = new boolean[xlen + 1][ylen + 1];
		val = new double[xlen + 1][ylen + 1];
		xtm = new double[minlen][3];
		ytm = new double[minlen][3];
		xt = new double[xlen][3];
		r1 = new double[minlen][3];
		r2 = new double[minlen][3];
	}

	/**
	 * Align two protein chains with TM-align.
	 *
	 * @param x coordinates of chain 1 (usually CA atoms), x[i][0..2]. This
	 *            chain is superposed onto chain 2.
	 * @param y coordinates of chain 2, y[i][0..2]
	 * @param seqx one-letter sequence of chain 1, same length as x. Used only
	 *            for the sequence identity and the alignment strings.
	 * @param seqy one-letter sequence of chain 2, same length as y
	 * @param params the parameters, or null for the defaults
	 * @return the alignment
	 * @throws IllegalArgumentException if a chain has fewer than 3 residues,
	 *             or the sequences do not match the coordinates in length
	 */
	public static TmAlignResult align(double[][] x, double[][] y, char[] seqx, char[] seqy,
			TmAlignParameters params) {
		if (params == null)
			params = new TmAlignParameters();
		if (x.length < 3 || y.length < 3)
			throw new IllegalArgumentException("TM-align needs at least 3 residues in each chain, got "
					+ x.length + " and " + y.length);
		if (seqx.length != x.length || seqy.length != y.length)
			throw new IllegalArgumentException("Sequence lengths do not match coordinate array lengths");
		return new TmAlignCalculator(x, y, seqx, seqy, params.getFast()).run(params);
	}

	// ---------------------------------------------------------------------
	// geometry helpers

	/** Squared distance */
	private static double dist(double[] x, double[] y) {
		double d1 = x[0] - y[0];
		double d2 = x[1] - y[1];
		double d3 = x[2] - y[2];
		return d1 * d1 + d2 * d2 + d3 * d3;
	}

	private static double dot(double[] a, double[] b) {
		return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
	}

	private static void transform(double[] t, double[][] u, double[] x, double[] x1) {
		x1[0] = t[0] + dot(u[0], x);
		x1[1] = t[1] + dot(u[1], x);
		x1[2] = t[2] + dot(u[2], x);
	}

	private static void doRotation(double[][] x, double[][] x1, int len, double[] t, double[][] u) {
		for (int i = 0; i < len; i++)
			transform(t, u, x[i], x1[i]);
	}

	/**
	 * Least-squares superposition of the first n points of x onto y:
	 * {@code u*x[i]+t ~ y[i]}. With no points, u is the identity and t zero.
	 */
	private void superpose(double[][] x, double[][] y, int n, double[] t, double[][] u) {
		if (n < 1) {
			for (int i = 0; i < 3; i++) {
				t[i] = 0;
				for (int j = 0; j < 3; j++)
					u[i][j] = i == j ? 1 : 0;
			}
			return;
		}
		Matrix4d m = qcp.superpose(toPoints(y, n), toPoints(x, n));
		for (int i = 0; i < 3; i++) {
			t[i] = m.getElement(i, 3);
			for (int j = 0; j < 3; j++)
				u[i][j] = m.getElement(i, j);
		}
	}

	/** RMSD of the first n points of x and y after optimal superposition */
	private double rmsd(double[][] x, double[][] y, int n) {
		if (n < 1)
			return Double.NaN;
		return qcp.getRmsd(toPoints(y, n), toPoints(x, n));
	}

	private static Point3d[] toPoints(double[][] x, int n) {
		Point3d[] p = new Point3d[n];
		for (int i = 0; i < n; i++)
			p[i] = new Point3d(x[i]);
		return p;
	}

	private static void copy3(double[] from, double[] to) {
		to[0] = from[0];
		to[1] = from[1];
		to[2] = from[2];
	}

	private static void copyTU(double[] t, double[][] u, double[] t0, double[][] u0) {
		for (int i = 0; i < 3; i++) {
			t0[i] = t[i];
			for (int j = 0; j < 3; j++)
				u0[i][j] = u[i][j];
		}
	}

	// ---------------------------------------------------------------------
	// parameters

	/** d0 and related values; the outputs of the parameter_set4* functions */
	private static final class Params {
		double d0Min, lnorm, scoreD8, d0, d0Search, dcu0;
	}

	private static Params parameterSet4Search(int xlen, int ylen) {
		Params p = new Params();
		p.dcu0 = 4.25;
		p.lnorm = Math.min(xlen, ylen);
		if (p.lnorm <= 19)
			p.d0 = 0.168;
		else
			p.d0 = 1.24 * Math.pow(p.lnorm * 1.0 - 15, 1.0 / 3) - 1.8;
		p.d0Min = p.d0 + 0.8;
		p.d0 = p.d0Min;
		p.d0Search = clampD0Search(p.d0);
		p.scoreD8 = 1.5 * Math.pow(p.lnorm * 1.0, 0.3) + 3.5;
		return p;
	}

	private static void parameterSet4Final(double len, Params p) {
		p.d0Min = 0.5;
		p.lnorm = len;
		if (p.lnorm <= 21)
			p.d0 = 0.5;
		else
			p.d0 = 1.24 * Math.pow(p.lnorm * 1.0 - 15, 1.0 / 3) - 1.8;
		if (p.d0 < p.d0Min)
			p.d0 = p.d0Min;
		p.d0Search = clampD0Search(p.d0);
	}

	private static void parameterSet4Scale(int len, double dS, Params p) {
		p.d0 = dS;
		p.lnorm = len;
		p.d0Search = clampD0Search(p.d0);
	}

	private static double clampD0Search(double d0) {
		double d0Search = d0;
		if (d0Search > 8)
			d0Search = 8;
		if (d0Search < 4.5)
			d0Search = 4.5;
		return d0Search;
	}

	// ---------------------------------------------------------------------
	// dynamic programming

	/*
	 * Partial implementation of Needleman-Wunsch dynamic programming, as in
	 * TM-align: gap jumping is not considered, which is fine because gap
	 * opening and extension penalties are equal. Output: j2i[0..len2-1] is
	 * the index in 1 aligned to j in 2, or -1.
	 */

	/** NWDP_TM with a precomputed score matrix score[1..len1][1..len2] */
	private void nwdpScore(int len1, int len2, double gapOpen, int[] j2i) {
		nwdpInit(len1, len2, j2i);
		for (int i = 1; i <= len1; i++) {
			for (int j = 1; j <= len2; j++) {
				fillCell(i, j, val[i - 1][j - 1] + score[i][j], gapOpen);
			}
		}
		nwdpTraceback(len1, len2, gapOpen, j2i);
	}

	/** NWDP_TM scoring superposed distances: x rotated by (t,u) */
	private void nwdpRotated(double[][] x, double[][] y, int len1, int len2, double[] t, double[][] u,
			double d02, double gapOpen, int[] j2i) {
		nwdpInit(len1, len2, j2i);
		double[] xx = new double[3];
		for (int i = 1; i <= len1; i++) {
			transform(t, u, x[i - 1], xx);
			for (int j = 1; j <= len2; j++) {
				double dij = dist(xx, y[j - 1]);
				fillCell(i, j, val[i - 1][j - 1] + 1.0 / (1 + dij / d02), gapOpen);
			}
		}
		nwdpTraceback(len1, len2, gapOpen, j2i);
	}

	/** NWDP_TM scoring secondary structure identity */
	private void nwdpSecondary(char[] secx, char[] secy, int len1, int len2, double gapOpen, int[] j2i) {
		nwdpInit(len1, len2, j2i);
		for (int i = 1; i <= len1; i++) {
			for (int j = 1; j <= len2; j++) {
				fillCell(i, j, val[i - 1][j - 1] + (secx[i - 1] == secy[j - 1] ? 1.0 : 0.0), gapOpen);
			}
		}
		nwdpTraceback(len1, len2, gapOpen, j2i);
	}

	private void nwdpInit(int len1, int len2, int[] j2i) {
		for (int i = 0; i <= len1; i++) {
			val[i][0] = 0;
			path[i][0] = false;
		}
		for (int j = 0; j <= len2; j++) {
			val[0][j] = 0;
			path[0][j] = false;
			j2i[j] = -1;
		}
	}

	private void fillCell(int i, int j, double d, double gapOpen) {
		double h = val[i - 1][j];
		if (path[i - 1][j])
			h += gapOpen;
		double v = val[i][j - 1];
		if (path[i][j - 1])
			v += gapOpen;
		if (d >= h && d >= v) {
			path[i][j] = true;
			val[i][j] = d;
		} else {
			path[i][j] = false;
			val[i][j] = (v >= h) ? v : h;
		}
	}

	private void nwdpTraceback(int len1, int len2, double gapOpen, int[] j2i) {
		int i = len1;
		int j = len2;
		while (i > 0 && j > 0) {
			if (path[i][j]) {
				j2i[j - 1] = i - 1;
				i--;
				j--;
			} else {
				double h = val[i - 1][j];
				if (path[i - 1][j])
					h += gapOpen;
				double v = val[i][j - 1];
				if (path[i][j - 1])
					v += gapOpen;
				if (v >= h)
					j--;
				else
					i--;
			}
		}
	}

	// ---------------------------------------------------------------------
	// TM-score search

	/**
	 * score_fun8 / score_fun8_standard: collect pairs closer than d and sum
	 * the TM-score terms.
	 *
	 * @param norm the normalization; score is the sum divided by it
	 * @return {n_cut, score} via iAli and the returned score; n_cut is
	 *         stored in nCut[0]
	 */
	private static double scoreFun8(double[][] xa, double[][] ya, int nAli, double d, int[] iAli,
			int[] nCut, boolean onlyBelowD8, double norm, double scoreD8, double d0) {
		double scoreSum;
		double dTmp = d * d;
		double d02 = d0 * d0;
		double scoreD8Cut = scoreD8 * scoreD8;
		int n;
		int inc = 0;
		while (true) {
			n = 0;
			scoreSum = 0;
			for (int i = 0; i < nAli; i++) {
				double di = dist(xa[i], ya[i]);
				if (di < dTmp) {
					iAli[n] = i;
					n++;
				}
				if (onlyBelowD8) {
					if (di <= scoreD8Cut)
						scoreSum += 1 / (1 + di / d02);
				} else
					scoreSum += 1 / (1 + di / d02);
			}
			// not enough feasible pairs: relax the threshold
			if (n < 3 && nAli > 3) {
				inc++;
				double dinc = d + inc * 0.5;
				dTmp = dinc * dinc;
			} else
				break;
		}
		nCut[0] = n;
		return scoreSum / norm;
	}

	/**
	 * TMscore8_search (normByLnorm=true) and TMscore8_search_standard
	 * (normByLnorm=false, normalized by the number of aligned pairs): find
	 * the superposition of xtm onto ytm that maximizes the TM-score, starting
	 * from fragments of decreasing length.
	 */
	private double tmscore8Search(double[][] xtm, double[][] ytm, double[][] xt, int lali,
			double[] t0, double[][] u0, int simplifyStep, boolean onlyBelowD8,
			double localD0Search, boolean normByLnorm, double lnorm, double scoreD8, double d0) {
		int i, m;
		double scoreMax, scoreV;
		int[] kAli = new int[lali];
		int ka, k;
		double[] t = new double[3];
		double[][] u = new double[3][3];
		double d;
		double norm = normByLnorm ? lnorm : lali;

		int nIt = 20;
		int nInitMax = 6;
		int[] lIni = new int[nInitMax];
		int lIniMin = 4;
		if (lali < lIniMin)
			lIniMin = lali;

		int nInit = 0, iInit;
		for (i = 0; i < nInitMax - 1; i++) {
			nInit++;
			lIni[i] = (int) (lali / Math.pow(2.0, i));
			if (lIni[i] <= lIniMin) {
				lIni[i] = lIniMin;
				break;
			}
		}
		if (i == nInitMax - 1) {
			nInit++;
			lIni[i] = lIniMin;
		}

		scoreMax = -1;
		int[] iAli = new int[lali];
		int[] nCut = new int[1];
		int lFrag, iLMax;

		for (iInit = 0; iInit < nInit; iInit++) {
			lFrag = lIni[iInit];
			iLMax = lali - lFrag;

			i = 0;
			while (true) {
				// extract the fragment starting from position i
				ka = 0;
				for (k = 0; k < lFrag; k++) {
					int kk = k + i;
					copy3(xtm[kk], r1[k]);
					copy3(ytm[kk], r2[k]);
					kAli[ka] = kk;
					ka++;
				}

				superpose(r1, r2, lFrag, t, u);
				doRotation(xtm, xt, lali, t, u);

				d = localD0Search - 1;
				scoreV = scoreFun8(xt, ytm, lali, d, iAli, nCut, onlyBelowD8, norm, scoreD8, d0);
				if (scoreV > scoreMax) {
					scoreMax = scoreV;
					copyTU(t, u, t0, u0);
				}

				// try to extend the alignment iteratively
				d = localD0Search + 1;
				for (int it = 0; it < nIt; it++) {
					ka = 0;
					for (k = 0; k < nCut[0]; k++) {
						m = iAli[k];
						copy3(xtm[m], r1[k]);
						copy3(ytm[m], r2[k]);
						kAli[ka] = m;
						ka++;
					}
					superpose(r1, r2, nCut[0], t, u);
					doRotation(xtm, xt, lali, t, u);
					scoreV = scoreFun8(xt, ytm, lali, d, iAli, nCut, onlyBelowD8, norm, scoreD8, d0);
					if (scoreV > scoreMax) {
						scoreMax = scoreV;
						copyTU(t, u, t0, u0);
					}

					// check if it converges
					if (nCut[0] == ka) {
						for (k = 0; k < nCut[0]; k++) {
							if (iAli[k] != kAli[k])
								break;
						}
						if (k == nCut[0])
							break;
					}
				}

				if (i < iLMax) {
					i = i + simplifyStep;
					if (i > iLMax)
						i = iLMax; // use the last missed fragment
				} else if (i >= iLMax)
					break;
			}
		}
		return scoreMax;
	}

	/** Copy the aligned pairs of invmap into xtm/ytm; returns their number */
	private int collectAligned(int[] invmap) {
		int k = 0;
		for (int j = 0; j < ylen; j++) {
			int i = invmap[j];
			if (i >= 0) {
				copy3(xa[i], xtm[k]);
				copy3(ya[j], ytm[k]);
				k++;
			}
		}
		return k;
	}

	/** detailed_search: best TM-score superposition for the alignment invmap */
	private double detailedSearch(int[] invmap, double[] t, double[][] u, int simplifyStep,
			boolean onlyBelowD8, double localD0Search, double lnorm, double scoreD8, double d0) {
		int k = collectAligned(invmap);
		return tmscore8Search(xtm, ytm, xt, k, t, u, simplifyStep, onlyBelowD8, localD0Search, true,
				lnorm, scoreD8, d0);
	}

	/** detailed_search_standard with bNormalize=false */
	private double detailedSearchStandard(int[] invmap, double[] t, double[][] u, int simplifyStep,
			boolean onlyBelowD8, double localD0Search, double scoreD8, double d0) {
		int k = collectAligned(invmap);
		return tmscore8Search(xtm, ytm, xt, k, t, u, simplifyStep, onlyBelowD8, localD0Search, false,
				0, scoreD8, d0);
	}

	/**
	 * get_score_fast: approximate score of an alignment in three iterations
	 * of superposition.
	 */
	private double getScoreFast(int[] invmap, double d0, double d0Search, double[] t, double[][] u) {
		double tmscore, tmscore1, tmscore2;
		int i, j, k;

		k = 0;
		for (j = 0; j < ylen; j++) {
			i = invmap[j];
			if (i >= 0) {
				copy3(xa[i], r1[k]);
				copy3(ya[j], r2[k]);
				copy3(xa[i], xtm[k]);
				copy3(ya[j], ytm[k]);
				k++;
			}
		}
		superpose(r1, r2, k, t, u);

		double di;
		final int len = k;
		double[] dis = new double[len];
		double d00 = d0Search;
		double d002 = d00 * d00;
		double d02 = d0 * d0;

		int nAli = k;
		double[] xrot = new double[3];
		tmscore = 0;
		for (k = 0; k < nAli; k++) {
			transform(t, u, xtm[k], xrot);
			di = dist(xrot, ytm[k]);
			dis[k] = di;
			tmscore += 1 / (1 + di / d02);
		}

		// second iteration
		double d002t = d002;
		while (true) {
			j = 0;
			for (k = 0; k < nAli; k++) {
				if (dis[k] <= d002t) {
					copy3(xtm[k], r1[j]);
					copy3(ytm[k], r2[j]);
					j++;
				}
			}
			// not enough feasible pairs: relax the threshold
			if (j < 3 && nAli > 3)
				d002t += 0.5;
			else
				break;
		}

		if (nAli != j) {
			superpose(r1, r2, j, t, u);
			tmscore1 = 0;
			for (k = 0; k < nAli; k++) {
				transform(t, u, xtm[k], xrot);
				di = dist(xrot, ytm[k]);
				dis[k] = di;
				tmscore1 += 1 / (1 + di / d02);
			}

			// third iteration
			d002t = d002 + 1;
			while (true) {
				j = 0;
				for (k = 0; k < nAli; k++) {
					if (dis[k] <= d002t) {
						copy3(xtm[k], r1[j]);
						copy3(ytm[k], r2[j]);
						j++;
					}
				}
				if (j < 3 && nAli > 3)
					d002t += 0.5;
				else
					break;
			}

			superpose(r1, r2, j, t, u);
			tmscore2 = 0;
			for (k = 0; k < nAli; k++) {
				transform(t, u, xtm[k], xrot);
				di = dist(xrot, ytm[k]);
				tmscore2 += 1 / (1 + di / d02);
			}
		} else {
			tmscore1 = tmscore;
			tmscore2 = tmscore;
		}

		if (tmscore1 >= tmscore)
			tmscore = tmscore1;
		if (tmscore2 >= tmscore)
			tmscore = tmscore2;
		return tmscore;
	}

	// ---------------------------------------------------------------------
	// initial alignments

	/** get_initial: gapless threading */
	private double getInitial(int[] y2x, double d0, double d0Search, double[] t, double[][] u) {
		int minLen = Math.min(xlen, ylen);
		int minAli = minLen / 2;
		if (minAli <= 5)
			minAli = 5;
		int n1 = -ylen + minAli;
		int n2 = xlen - minAli;

		int i, j, k, kBest;
		double tmscore, tmscoreMax = -1;

		kBest = n1;
		for (k = n1; k <= n2; k += fastOpt ? 5 : 1) {
			for (j = 0; j < ylen; j++) {
				i = j + k;
				y2x[j] = (i >= 0 && i < xlen) ? i : -1;
			}
			tmscore = getScoreFast(y2x, d0, d0Search, t, u);
			if (tmscore >= tmscoreMax) {
				tmscoreMax = tmscore;
				kBest = k;
			}
		}

		k = kBest;
		for (j = 0; j < ylen; j++) {
			i = j + k;
			y2x[j] = (i >= 0 && i < xlen) ? i : -1;
		}
		return tmscoreMax;
	}

	/** sec_str */
	private static char secStr(double dis13, double dis14, double dis15, double dis24, double dis25,
			double dis35) {
		double delta = 2.1;
		if (Math.abs(dis15 - 6.37) < delta && Math.abs(dis14 - 5.18) < delta
				&& Math.abs(dis25 - 5.18) < delta && Math.abs(dis13 - 5.45) < delta
				&& Math.abs(dis24 - 5.45) < delta && Math.abs(dis35 - 5.45) < delta) {
			return 'H'; // helix
		}
		delta = 1.42;
		if (Math.abs(dis15 - 13) < delta && Math.abs(dis14 - 10.4) < delta
				&& Math.abs(dis25 - 10.4) < delta && Math.abs(dis13 - 6.1) < delta
				&& Math.abs(dis24 - 6.1) < delta && Math.abs(dis35 - 6.1) < delta) {
			return 'E'; // strand
		}
		if (dis15 < 8)
			return 'T'; // turn
		return 'C';
	}

	/**
	 * make_sec: TM-align's secondary structure assignment from CA geometry.
	 * 'H' helix, 'E' strand, 'T' turn, 'C' coil.
	 */
	static char[] makeSec(double[][] x) {
		int len = x.length;
		char[] sec = new char[len];
		for (int i = 0; i < len; i++) {
			sec[i] = 'C';
			int j1 = i - 2, j2 = i - 1, j3 = i, j4 = i + 1, j5 = i + 2;
			if (j1 >= 0 && j5 < len) {
				double d13 = Math.sqrt(dist(x[j1], x[j3]));
				double d14 = Math.sqrt(dist(x[j1], x[j4]));
				double d15 = Math.sqrt(dist(x[j1], x[j5]));
				double d24 = Math.sqrt(dist(x[j2], x[j4]));
				double d25 = Math.sqrt(dist(x[j2], x[j5]));
				double d35 = Math.sqrt(dist(x[j3], x[j5]));
				sec[i] = secStr(d13, d14, d15, d24, d25, d35);
			}
		}
		return sec;
	}

	/** get_initial5: local superposition of fragments */
	private boolean getInitial5(int[] y2x, double d0, double d0Search, double d0Min) {
		double gl;
		double[] t = new double[3];
		double[][] u = new double[3][3];

		double d01 = d0 + 1.5;
		if (d01 < d0Min)
			d01 = d0Min;
		double d02 = d01 * d01;

		double glMax = 0;
		int aL = Math.min(xlen, ylen);
		int[] invmap = new int[ylen + 1];

		int nJump1 = jump(xlen);
		int nJump2 = jump(ylen);

		int[] nFrag = {20, 100};
		if (nFrag[0] > aL / 3)
			nFrag[0] = aL / 3;
		if (nFrag[1] > aL / 2)
			nFrag[1] = aL / 2;

		if (fastOpt) {
			nJump1 *= 5;
			nJump2 *= 5;
		}
		boolean flag = false;
		for (int iFrag = 0; iFrag < 2; iFrag++) {
			int m1 = xlen - nFrag[iFrag] + 1;
			int m2 = ylen - nFrag[iFrag] + 1;

			for (int i = 0; i < m1; i = i + nJump1) {
				for (int j = 0; j < m2; j = j + nJump2) {
					for (int k = 0; k < nFrag[iFrag]; k++) {
						copy3(xa[k + i], r1[k]);
						copy3(ya[k + j], r2[k]);
					}

					superpose(r1, r2, nFrag[iFrag], t, u);

					double gapOpen = 0.0;
					nwdpRotated(xa, ya, xlen, ylen, t, u, d02, gapOpen, invmap);
					gl = getScoreFast(invmap, d0, d0Search, t, u);
					if (gl > glMax) {
						glMax = gl;
						System.arraycopy(invmap, 0, y2x, 0, ylen);
						flag = true;
					}
				}
			}
		}
		return flag;
	}

	private static int jump(int len) {
		int n;
		if (len > 250)
			n = 45;
		else if (len > 200)
			n = 35;
		else if (len > 150)
			n = 25;
		else
			n = 15;
		if (n > len / 3)
			n = len / 3;
		return n;
	}

	/** score_matrix_rmsd_sec + NWDP_TM: get_initial_ssplus */
	private void getInitialSsplus(char[] secx, char[] secy, int[] y2x0, int[] y2x, double d0Min,
			double d0) {
		double[] t = new double[3];
		double[][] u = new double[3][3];
		double d01 = d0 + 1.5;
		if (d01 < d0Min)
			d01 = d0Min;
		double d02 = d01 * d01;

		double[] xx = new double[3];
		int k = 0;
		for (int j = 0; j < ylen; j++) {
			int i = y2x0[j];
			if (i >= 0) {
				copy3(xa[i], r1[k]);
				copy3(ya[j], r2[k]);
				k++;
			}
		}
		superpose(r1, r2, k, t, u);

		for (int ii = 0; ii < xlen; ii++) {
			transform(t, u, xa[ii], xx);
			for (int jj = 0; jj < ylen; jj++) {
				double dij = dist(xx, ya[jj]);
				if (secx[ii] == secy[jj])
					score[ii + 1][jj + 1] = 1.0 / (1 + dij / d02) + 0.5;
				else
					score[ii + 1][jj + 1] = 1.0 / (1 + dij / d02);
			}
		}

		nwdpScore(xlen, ylen, -1.0, y2x);
	}

	/** find_max_frag: longest stretch of consecutive residues */
	private int[] findMaxFrag(double[][] x, int len, double dcu0) {
		int startMax = 0, endMax = 0;
		int rMin, fraMin = 4;
		if (fastOpt)
			fraMin = 8;
		int start;
		int lfrMax = 0;

		rMin = (int) (len * 1.0 / 3.0);
		if (rMin > fraMin)
			rMin = fraMin;

		int inc = 0;
		double dcu0Cut = dcu0 * dcu0;
		double dcuCut = dcu0Cut;

		while (lfrMax < rMin) {
			lfrMax = 0;
			int j = 1;
			start = 0;
			for (int i = 1; i < len; i++) {
				if (dist(x[i - 1], x[i]) < dcuCut) {
					j++;
					if (i == len - 1) {
						if (j > lfrMax) {
							lfrMax = j;
							startMax = start;
							endMax = i;
						}
						j = 1;
					}
				} else {
					if (j > lfrMax) {
						lfrMax = j;
						startMax = start;
						endMax = i - 1;
					}
					j = 1;
					start = i;
				}
			}

			if (lfrMax < rMin) {
				inc++;
				double dinc = Math.pow(1.1, inc) * dcu0;
				dcuCut = dinc * dinc;
			}
		}
		return new int[] {startMax, endMax};
	}

	/** Gapless threading of fragment ifr[0..lfr) of x against all of y */
	private double threadXFragment(int[] ifr, int lfr, int[] y2x, int[] y2xTmp, double d0,
			double d0Search, double[] t, double[][] u, int fraMin1, int step, double tmscoreMax) {
		int minLen = Math.min(lfr, ylen);
		int minAli = (int) (minLen / 2.5);
		if (minAli <= fraMin1)
			minAli = fraMin1;
		int n1 = -ylen + minAli;
		int n2 = lfr - minAli;
		for (int k = n1; k <= n2; k += step) {
			for (int j = 0; j < ylen; j++) {
				int i = j + k;
				y2xTmp[j] = (i >= 0 && i < lfr) ? ifr[i] : -1;
			}
			double tmscore = getScoreFast(y2xTmp, d0, d0Search, t, u);
			if (tmscore >= tmscoreMax) {
				tmscoreMax = tmscore;
				System.arraycopy(y2xTmp, 0, y2x, 0, ylen);
			}
		}
		return tmscoreMax;
	}

	/** Gapless threading of fragment ifr[0..lfr) of y against all of x */
	private double threadYFragment(int[] ifr, int lfr, int[] y2x, int[] y2xTmp, double d0,
			double d0Search, double[] t, double[][] u, int fraMin1, double tmscoreMax) {
		int minLen = Math.min(xlen, lfr);
		int minAli = (int) (minLen / 2.5);
		if (minAli <= fraMin1)
			minAli = fraMin1;
		int n1 = -lfr + minAli;
		int n2 = xlen - minAli;
		for (int k = n1; k <= n2; k++) {
			for (int j = 0; j < ylen; j++)
				y2xTmp[j] = -1;
			for (int j = 0; j < lfr; j++) {
				int i = j + k;
				if (i >= 0 && i < xlen)
					y2xTmp[ifr[j]] = i;
			}
			double tmscore = getScoreFast(y2xTmp, d0, d0Search, t, u);
			if (tmscore >= tmscoreMax) {
				tmscoreMax = tmscore;
				System.arraycopy(y2xTmp, 0, y2x, 0, ylen);
			}
		}
		return tmscoreMax;
	}

	/** Drop the first 10% and last 11% of a full-length fragment */
	private static int trimFragment(int[] ifr, int lfr, int l0) {
		if (lfr != l0)
			return lfr;
		int n1 = (int) (l0 * 0.1);
		int n2 = (int) (l0 * 0.89);
		int j = 0;
		for (int i = n1; i <= n2; i++) {
			ifr[j] = ifr[i];
			j++;
		}
		return j;
	}

	/** get_initial_fgt: fragment gapless threading */
	private double getInitialFgt(int[] y2x, double d0, double d0Search, double dcu0, double[] t,
			double[][] u) {
		int fraMin = 4;
		if (fastOpt)
			fraMin = 8;
		int fraMin1 = fraMin - 1;

		int[] xse = findMaxFrag(xa, xlen, dcu0);
		int[] yse = findMaxFrag(ya, ylen, dcu0);
		int xstart = xse[0], xend = xse[1];
		int ystart = yse[0], yend = yse[1];

		int lx = xend - xstart + 1;
		int ly = yend - ystart + 1;
		int lFr = Math.min(lx, ly);
		int[] ifr = new int[Math.max(lFr, Math.max(lx, ly))];
		int[] y2xTmp = new int[ylen + 1];

		if (lx < ly || (lx == ly && xlen < ylen)) {
			for (int i = 0; i < lFr; i++)
				ifr[i] = xstart + i;
		} else if (lx > ly || (lx == ly && xlen > ylen)) {
			for (int i = 0; i < lFr; i++)
				ifr[i] = ystart + i;
		} else {
			// lx==ly and xlen==ylen: try both, to keep the result symmetric
			int l0 = xlen;
			double tmscoreMax = -1;

			// part 1, fragment of x
			for (int i = 0; i < lFr; i++)
				ifr[i] = xstart + i;
			lFr = trimFragment(ifr, lFr, l0);
			tmscoreMax = threadXFragment(ifr, lFr, y2x, y2xTmp, d0, d0Search, t, u, fraMin1,
					fastOpt ? 3 : 1, tmscoreMax);

			// part 2, fragment of y
			lFr = ly;
			for (int i = 0; i < lFr; i++)
				ifr[i] = ystart + i;
			lFr = trimFragment(ifr, lFr, l0);
			tmscoreMax = threadYFragment(ifr, lFr, y2x, y2xTmp, d0, d0Search, t, u, fraMin1,
					tmscoreMax);
			return tmscoreMax;
		}

		int l0 = Math.min(xlen, ylen);
		lFr = trimFragment(ifr, lFr, l0);

		double tmscoreMax = -1;
		if (lx < ly || (lx == ly && xlen <= ylen)) {
			tmscoreMax = threadXFragment(ifr, lFr, y2x, y2xTmp, d0, d0Search, t, u, fraMin1,
					fastOpt ? 3 : 1, tmscoreMax);
		} else {
			tmscoreMax = threadYFragment(ifr, lFr, y2x, y2xTmp, d0, d0Search, t, u, fraMin1,
					tmscoreMax);
		}
		return tmscoreMax;
	}

	/**
	 * DP_iter: iterate dynamic programming and TM-score superposition to find
	 * the alignment with the best TM-score.
	 */
	private double dpIter(double[] t, double[][] u, int[] invmap0, int g1, int g2, int iterationMax,
			double localD0Search, double lnorm, double d0, double scoreD8) {
		double[] gapOpen = {-0.6, 0};
		int[] invmap = new int[ylen + 1];

		double tmscore, tmscoreMax, tmscoreOld = 0;
		int simplifyStep = 40;
		tmscoreMax = -1;

		double d02 = d0 * d0;
		for (int g = g1; g < g2; g++) {
			for (int iteration = 0; iteration < iterationMax; iteration++) {
				nwdpRotated(xa, ya, xlen, ylen, t, u, d02, gapOpen[g], invmap);

				int k = collectAligned(invmap);

				tmscore = tmscore8Search(xtm, ytm, xt, k, t, u, simplifyStep, true, localD0Search,
						true, lnorm, scoreD8, d0);

				if (tmscore > tmscoreMax) {
					tmscoreMax = tmscore;
					System.arraycopy(invmap, 0, invmap0, 0, ylen);
				}

				if (iteration > 0) {
					if (Math.abs(tmscoreOld - tmscore) < 0.000001)
						break;
				}
				tmscoreOld = tmscore;
			}
		}
		return tmscoreMax;
	}

	// ---------------------------------------------------------------------
	// main driver

	/** TMalign_main, without the -i/-I/-cp/TMcut options */
	private TmAlignResult run(TmAlignParameters params) {
		char[] secx = makeSec(xa);
		char[] secy = makeSec(ya);

		double[] t = new double[3];
		double[][] u = new double[3][3];
		double[] t0 = new double[3];
		double[][] u0 = new double[3][3];

		Params p = parameterSet4Search(xlen, ylen);
		double d0Min = p.d0Min;
		double lnorm = p.lnorm;
		double scoreD8 = p.scoreD8;
		double d0 = p.d0;
		double d0Search = p.d0Search;
		double dcu0 = p.dcu0;
		int simplifyStep = 40;

		int[] invmap0 = new int[ylen + 1];
		int[] invmap = new int[ylen + 1];
		double tm, tmMax = -1;
		for (int i = 0; i < ylen; i++)
			invmap0[i] = -1;

		double ddcc = 0.4;
		if (lnorm <= 40)
			ddcc = 0.1;
		double localD0Search = d0Search;
		int dpIterations = fastOpt ? 2 : 30;

		// initial alignment with gapless threading
		getInitial(invmap0, d0, d0Search, t, u);
		tm = detailedSearch(invmap0, t, u, simplifyStep, true, localD0Search, lnorm, scoreD8, d0);
		if (tm > tmMax)
			tmMax = tm;
		tm = dpIter(t, u, invmap, 0, 2, dpIterations, localD0Search, lnorm, d0, scoreD8);
		if (tm > tmMax) {
			tmMax = tm;
			System.arraycopy(invmap, 0, invmap0, 0, ylen);
		}

		// initial alignment from secondary structure
		nwdpSecondary(secx, secy, xlen, ylen, -1.0, invmap);
		tm = detailedSearch(invmap, t, u, simplifyStep, true, localD0Search, lnorm, scoreD8, d0);
		if (tm > tmMax) {
			tmMax = tm;
			System.arraycopy(invmap, 0, invmap0, 0, ylen);
		}
		if (tm > tmMax * 0.2) {
			tm = dpIter(t, u, invmap, 0, 2, dpIterations, localD0Search, lnorm, d0, scoreD8);
			if (tm > tmMax) {
				tmMax = tm;
				System.arraycopy(invmap, 0, invmap0, 0, ylen);
			}
		}

		// initial alignment from local superposition
		if (getInitial5(invmap, d0, d0Search, d0Min)) {
			tm = detailedSearch(invmap, t, u, simplifyStep, true, localD0Search, lnorm, scoreD8, d0);
			if (tm > tmMax) {
				tmMax = tm;
				System.arraycopy(invmap, 0, invmap0, 0, ylen);
			}
			if (tm > tmMax * ddcc) {
				tm = dpIter(t, u, invmap, 0, 2, 2, localD0Search, lnorm, d0, scoreD8);
				if (tm > tmMax) {
					tmMax = tm;
					System.arraycopy(invmap, 0, invmap0, 0, ylen);
				}
			}
		}

		// initial alignment from local superposition + secondary structure
		getInitialSsplus(secx, secy, invmap0, invmap, d0Min, d0);
		tm = detailedSearch(invmap, t, u, simplifyStep, true, localD0Search, lnorm, scoreD8, d0);
		if (tm > tmMax) {
			tmMax = tm;
			System.arraycopy(invmap, 0, invmap0, 0, ylen);
		}
		if (tm > tmMax * ddcc) {
			tm = dpIter(t, u, invmap, 0, 2, dpIterations, localD0Search, lnorm, d0, scoreD8);
			if (tm > tmMax) {
				tmMax = tm;
				System.arraycopy(invmap, 0, invmap0, 0, ylen);
			}
		}

		// initial alignment from fragment gapless threading
		getInitialFgt(invmap, d0, d0Search, dcu0, t, u);
		tm = detailedSearch(invmap, t, u, simplifyStep, true, localD0Search, lnorm, scoreD8, d0);
		if (tm > tmMax) {
			tmMax = tm;
			System.arraycopy(invmap, 0, invmap0, 0, ylen);
		}
		if (tm > tmMax * ddcc) {
			tm = dpIter(t, u, invmap, 1, 2, 2, localD0Search, lnorm, d0, scoreD8);
			if (tm > tmMax) {
				tmMax = tm;
				System.arraycopy(invmap, 0, invmap0, 0, ylen);
			}
		}

		// the alignment will not change any more
		boolean anyAligned = false;
		for (int i = 0; i < ylen; i++) {
			if (invmap0[i] >= 0) {
				anyAligned = true;
				break;
			}
		}
		if (!anyAligned)
			return TmAlignResult.empty(xlen, ylen);

		// detailed TM-score search for the final alignment
		simplifyStep = fastOpt ? 40 : 1;
		detailedSearchStandard(invmap0, t, u, simplifyStep, true, localD0Search, scoreD8, d0);

		// select pairs with dist < d8 for the final TM-score and alignment
		int[] m1 = new int[xlen];
		int[] m2 = new int[ylen];
		doRotation(xa, xt, xlen, t, u);
		int k = 0;
		for (int j = 0; j < ylen; j++) {
			int i = invmap0[j];
			if (i >= 0) {
				double d = Math.sqrt(dist(xt[i], ya[j]));
				if (d <= scoreD8) {
					m1[k] = i;
					m2[k] = j;
					copy3(xa[i], xtm[k]);
					copy3(ya[j], ytm[k]);
					copy3(xt[i], r1[k]);
					copy3(ya[j], r2[k]);
					k++;
				}
			}
		}
		int nAli8 = k;

		double rmsd0 = rmsd(r1, r2, nAli8);

		// final TM-scores
		simplifyStep = 1;
		Params fp = new Params();

		// normalized by length of chain 2
		parameterSet4Final(ylen, fp);
		double d0A = fp.d0;
		double tm1 = tmscore8Search(xtm, ytm, xt, nAli8, t0, u0, simplifyStep, false, fp.d0Search,
				true, fp.lnorm, scoreD8, fp.d0);

		// normalized by length of chain 1
		parameterSet4Final(xlen + 0.0, fp);
		double d0B = fp.d0;
		double tm2 = tmscore8Search(xtm, ytm, xt, nAli8, t, u, simplifyStep, false, fp.d0Search,
				true, fp.lnorm, scoreD8, fp.d0);

		// optional normalizations; like the C++ program, each of these
		// replaces the superposition (t0, u0) that is reported
		double tmAvg = Double.NaN, d0Avg = Double.NaN;
		if (params.getNormalizeByAverageLength()) {
			parameterSet4Final((xlen + ylen) * 0.5, fp);
			d0Avg = fp.d0;
			tmAvg = tmscore8Search(xtm, ytm, xt, nAli8, t0, u0, simplifyStep, false, fp.d0Search,
					true, fp.lnorm, scoreD8, fp.d0);
		}
		double tmUser = Double.NaN, d0User = Double.NaN;
		if (params.getNormalizationLength() > 0) {
			parameterSet4Final(params.getNormalizationLength(), fp);
			d0User = fp.d0;
			tmUser = tmscore8Search(xtm, ytm, xt, nAli8, t0, u0, simplifyStep, false, fp.d0Search,
					true, fp.lnorm, scoreD8, fp.d0);
		}
		double d0Out = 5.0;
		double tmScaled = Double.NaN;
		if (params.getD0() > 0) {
			parameterSet4Scale(ylen, params.getD0(), fp);
			d0Out = params.getD0();
			tmScaled = tmscore8Search(xtm, ytm, xt, nAli8, t0, u0, simplifyStep, false, fp.d0Search,
					true, fp.lnorm, scoreD8, fp.d0);
		}

		// alignment strings from the reported superposition
		doRotation(xa, xt, xlen, t0, u0);
		int aliLen = xlen + ylen;
		char[] seqxA = new char[aliLen];
		char[] seqM = new char[aliLen];
		char[] seqyA = new char[aliLen];
		int kk = 0, iOld = 0, jOld = 0, nIdentical = 0;
		for (k = 0; k < nAli8; k++) {
			for (int i = iOld; i < m1[k]; i++) {
				seqxA[kk] = seqx[i];
				seqyA[kk] = '-';
				seqM[kk] = ' ';
				kk++;
			}
			for (int j = jOld; j < m2[k]; j++) {
				seqxA[kk] = '-';
				seqyA[kk] = seqy[j];
				seqM[kk] = ' ';
				kk++;
			}
			seqxA[kk] = seqx[m1[k]];
			seqyA[kk] = seqy[m2[k]];
			if (seqxA[kk] == seqyA[kk])
				nIdentical++;
			double d = Math.sqrt(dist(xt[m1[k]], ya[m2[k]]));
			seqM[kk] = d < d0Out ? ':' : '.';
			kk++;
			iOld = m1[k] + 1;
			jOld = m2[k] + 1;
		}
		for (int i = iOld; i < xlen; i++) {
			seqxA[kk] = seqx[i];
			seqyA[kk] = '-';
			seqM[kk] = ' ';
			kk++;
		}
		for (int j = jOld; j < ylen; j++) {
			seqxA[kk] = '-';
			seqyA[kk] = seqy[j];
			seqM[kk] = ' ';
			kk++;
		}

		int[] aligned1 = new int[nAli8];
		int[] aligned2 = new int[nAli8];
		System.arraycopy(m1, 0, aligned1, 0, nAli8);
		System.arraycopy(m2, 0, aligned2, 0, nAli8);

		return new TmAlignResult(xlen, ylen, aligned1, aligned2, rmsd0, nIdentical,
				tm2, d0B, tm1, d0A, tmAvg, d0Avg, tmUser, d0User, tmScaled, d0Out,
				t0, u0,
				new String(seqxA, 0, kk), new String(seqM, 0, kk), new String(seqyA, 0, kk));
	}
}
