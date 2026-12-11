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

package org.biojava.nbio.structure.geometry;

import javax.vecmath.Matrix3d;
import javax.vecmath.Matrix4d;
import javax.vecmath.Point3d;

import org.biojava.nbio.structure.jama.Matrix;
import org.biojava.nbio.structure.jama.SingularValueDecomposition;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Implementation of the Quaternion-Based Characteristic Polynomial algorithm
 * for RMSD and Superposition calculations.
 * <p>
 * Usage:
 * <p>
 * The input consists of 2 Point3d arrays of equal length. The input coordinates
 * are not changed.
 *
 * <pre>
 *    Point3d[] fixed = ...
 *    Point3d[] moved = ...
 *    SuperPositionQCP qcp = new SuperPositionQCP(false);
 * </pre>
 * <p>
 * A. Calculate the RMSD only (fastest)
 *
 * <pre>
 * double rmsd = qcp.getRmsd(fixed, moved);
 * </pre>
 * <p>
 * B. Calculate the 4x4 transformation (rotation and translation) matrix that
 * superposes moved onto fixed, either directly or after the RMSD
 *
 * <pre>
 * Matrix4d rottrans = qcp.superpose(fixed, moved);
 * Matrix4d rottrans = qcp.superposeAfterRmsd();
 * </pre>
 * <p>
 * C. Transform moved onto fixed
 *
 * <pre>
 * Matrix4d rottrans = qcp.superposeAndTransform(fixed, moved);
 * </pre>
 * <p>
 * Weighted variants with weights in [0, 1] are
 * {@link #getWeightedRmsd(Point3d[], Point3d[], double[])} and
 * {@link #weightedSuperpose(Point3d[], Point3d[], double[])}, and
 * {@link #getRmsd(double[][], double[][], int)} and
 * {@link #superpose(double[][], double[][], int)} take plain coordinate
 * arrays.
 * <p>
 * For maximum efficiency, create a SuperPositionQCP object once and reuse it.
 * An instance is not thread-safe, and every call returns the same Matrix4d
 * instance, which the next call overwrites: copy it to keep it.
 * <p>
 * Citations:
 * <p>
 * Liu P, Agrafiotis DK, &amp; Theobald DL (2011) Reply to comment on: "Fast
 * determination of the optimal rotation matrix for macromolecular
 * superpositions." Journal of Computational Chemistry 32(1):185-186.
 * [http://dx.doi.org/10.1002/jcc.21606]
 * <p>
 * Liu P, Agrafiotis DK, &amp; Theobald DL (2010) "Fast determination of the optimal
 * rotation matrix for macromolecular superpositions." Journal of Computational
 * Chemistry 31(7):1561-1563. [http://dx.doi.org/10.1002/jcc.21439]
 * <p>
 * Douglas L Theobald (2005) "Rapid calculation of RMSDs using a
 * quaternion-based characteristic polynomial." Acta Crystallogr A
 * 61(4):478-480. [http://dx.doi.org/10.1107/S0108767305015266 ]
 * <p>
 * This is an adoption of the original C code QCProt 1.4 (2012, October 10) to
 * Java. The original C source code is available from
 * http://theobald.brandeis.edu/qcp/ and was developed by
 * <p>
 * Douglas L. Theobald Department of Biochemistry MS 009 Brandeis University 415
 * South St Waltham, MA 02453 USA
 * <p>
 * dtheobald@brandeis.edu
 * <p>
 * Pu Liu Johnson &amp; Johnson Pharmaceutical Research and Development, L.L.C. 665
 * Stockton Drive Exton, PA 19341 USA
 * <p>
 * pliu24@its.jnj.com
 *
 * @author Douglas L. Theobald (original C code)
 * @author Pu Liu (original C code)
 * @author Peter Rose (adopted to Java)
 * @author Aleix Lafita (adopted to Java)
 */
public final class SuperPositionQCP extends SuperPositionAbstract {

	private static final Logger logger = LoggerFactory.getLogger(SuperPositionQCP.class);

	private double evec_prec = 1E-6;
	private double eval_prec = 1E-11;

	private Point3d[] x;
	private Point3d[] y;

	private double[] weight;
	private double wsum;

	// centroids of x (moved) and y (fixed); zero when centered
	private double xcx, xcy, xcz;
	private double ycx, ycy, ycz;

	private double e0;
	private Matrix3d rotmat = new Matrix3d();
	private Matrix4d transformation = new Matrix4d();
	private double rmsd = 0;
	private double Sxy, Sxz, Syx, Syz, Szx, Szy;
	private double SxxpSyy, Szz, mxEigenV, SyzmSzy, SxzmSzx, SxymSyx;
	private double SxxmSyy, SxypSyx, SxzpSzx;
	private double Syy, Sxx, SyzpSzy;
	private boolean rmsdCalculated = false;
	private boolean transformationCalculated = false;

	/**
	 * Default constructor for the quaternion based superposition algorithm.
	 *
	 * @param centered
	 *            true if the point arrays are centered at the origin (faster),
	 *            false otherwise
	 */
	public SuperPositionQCP(boolean centered) {
		super(centered);
	}

	/**
	 * Constructor with option to set the precision values.
	 *
	 * @param centered
	 *            true if the point arrays are centered at the origin (faster),
	 *            false otherwise
	 * @param evec_prec
	 *            required eigenvector precision, relative to the largest
	 *            eigenvalue
	 * @param eval_prec
	 *            required eigenvalue precision
	 */
	public SuperPositionQCP(boolean centered, double evec_prec, double eval_prec) {
		super(centered);
		this.evec_prec = evec_prec;
		this.eval_prec = eval_prec;
	}

	/**
	 * Sets the two input coordinate arrays. These input arrays must be of equal
	 * length. Input coordinates are not modified.
	 *
	 * @param x
	 *            3d points of reference coordinate set
	 * @param y
	 *            3d points of coordinate set for superposition
	 */
	private void set(Point3d[] x, Point3d[] y) {
		this.x = x;
		this.y = y;
		this.weight = null;
		rmsdCalculated = false;
		transformationCalculated = false;
	}

	/**
	 * Sets the two input coordinate arrays and weight array. All input arrays
	 * must be of equal length. Input coordinates are not modified.
	 *
	 * @param x
	 *            3d points of reference coordinate set
	 * @param y
	 *            3d points of coordinate set for superposition
	 * @param weight
	 *            a weight in the inclusive range [0,1] for each point
	 */
	private void set(Point3d[] x, Point3d[] y, double[] weight) {
		this.x = x;
		this.y = y;
		this.weight = weight;
		rmsdCalculated = false;
		transformationCalculated = false;
	}

	/**
	 * Return the RMSD of the superposition of input coordinate set y onto x.
	 * Note, this is the fasted way to calculate an RMSD without actually
	 * superposing the two sets. The calculation is performed "lazy", meaning
	 * calculations are only performed if necessary.
	 *
	 * @return root mean square deviation for superposition of y onto x
	 */
	private double getRmsd() {
		if (!rmsdCalculated) {
			calcRmsd(x, y);
			rmsdCalculated = true;
		}
		return rmsd;
	}

	/**
	 * Weighted superposition.
	 *
	 * @param fixed
	 * @param moved
	 * @param weight
	 *            array of weights for each equivalent point position
	 * @return
	 */
	public Matrix4d weightedSuperpose(Point3d[] fixed, Point3d[] moved, double[] weight) {
		set(moved, fixed, weight);
		getRotationMatrix();
		if (!centered) {
			calcTransformation();
		} else {
			transformation.set(rotmat);
		}
		return transformation;
	}

	private Matrix3d getRotationMatrix() {
		getRmsd();
		if (!transformationCalculated) {
			calcRotationMatrix();
			transformationCalculated = true;
		}
		return rotmat;
	}

	/**
	 * Calculates the RMSD value for superposition of y onto x. This requires
	 * the coordinates to be precentered.
	 *
	 * @param x
	 *            3d points of reference coordinate set
	 * @param y
	 *            3d points of coordinate set for superposition
	 */
	private void calcRmsd(Point3d[] x, Point3d[] y) {
		if (centered) {
			xcx = xcy = xcz = 0;
			ycx = ycy = ycz = 0;
			innerProduct(y, x, 0, 0, 0, 0, 0, 0);
		} else {
			// centre on the fly: the arrays are neither copied nor modified
			Point3d xc = centroid(x);
			Point3d yc = centroid(y);
			innerProduct(y, x, yc.x, yc.y, yc.z, xc.x, xc.y, xc.z);
			xcx = xc.x;
			xcy = xc.y;
			xcz = xc.z;
			ycx = yc.x;
			ycy = yc.y;
			ycz = yc.z;
		}
		calcRmsd(wsum);
	}

	/** Same arithmetic as {@link CalcPoint#centroid(Point3d[])} */
	private static Point3d centroid(Point3d[] x) {
		double cx = 0, cy = 0, cz = 0;
		for (Point3d p : x) {
			cx += p.x;
			cy += p.y;
			cz += p.z;
		}
		double s = 1.0 / x.length;
		return new Point3d(cx * s, cy * s, cz * s);
	}

	/**
	 * Superposition coords2 onto coords1 -- in other words, coords2 is rotated,
	 * coords1 is held fixed. The transformation maps p to R*(p - cx) + cy,
	 * i.e. its translation is cy - R*cx. With centered input both centroids
	 * are zero.
	 */
	private void calcTransformation() {
		transformation.set(rotmat);
		transformation.m03 = ycx - (rotmat.m00 * xcx + rotmat.m01 * xcy + rotmat.m02 * xcz);
		transformation.m13 = ycy - (rotmat.m10 * xcx + rotmat.m11 * xcy + rotmat.m12 * xcz);
		transformation.m23 = ycz - (rotmat.m20 * xcx + rotmat.m21 * xcy + rotmat.m22 * xcz);
	}

	/**
	 * Calculates the inner product between two coordinate sets, after
	 * subtracting the given centroids from them (optionally weighted, if
	 * weights set through {@link #set(Point3d[], Point3d[], double[])}). It
	 * also calculates an upper bound of the most positive root of the key
	 * matrix. http://theobald.brandeis.edu/qcp/qcprot.c
	 *
	 * @param coords1
	 * @param coords2
	 * @param c1x
	 *            centroid of coords1 (x, y, z), subtracted from each point
	 * @param c2x
	 *            centroid of coords2 (x, y, z), subtracted from each point
	 */
	private void innerProduct(Point3d[] coords1, Point3d[] coords2, double c1x, double c1y, double c1z,
			double c2x, double c2y, double c2z) {
		double x1, x2, y1, y2, z1, z2;
		double g1 = 0.0, g2 = 0.0;

		// accumulate in locals, not in the fields
		double Sxx = 0, Sxy = 0, Sxz = 0;
		double Syx = 0, Syy = 0, Syz = 0;
		double Szx = 0, Szy = 0, Szz = 0;

		if (weight != null) {
			double wsum = 0;
			for (int i = 0; i < coords1.length; i++) {
				double w = weight[i];
				wsum += w;

				double ax = coords1[i].x - c1x;
				double ay = coords1[i].y - c1y;
				double az = coords1[i].z - c1z;

				x1 = w * ax;
				y1 = w * ay;
				z1 = w * az;

				g1 += x1 * ax + y1 * ay + z1 * az;

				x2 = coords2[i].x - c2x;
				y2 = coords2[i].y - c2y;
				z2 = coords2[i].z - c2z;

				g2 += w * (x2 * x2 + y2 * y2 + z2 * z2);

				Sxx += (x1 * x2);
				Sxy += (x1 * y2);
				Sxz += (x1 * z2);

				Syx += (y1 * x2);
				Syy += (y1 * y2);
				Syz += (y1 * z2);

				Szx += (z1 * x2);
				Szy += (z1 * y2);
				Szz += (z1 * z2);
			}
			this.wsum = wsum;
		} else {
			for (int i = 0; i < coords1.length; i++) {
				x1 = coords1[i].x - c1x;
				y1 = coords1[i].y - c1y;
				z1 = coords1[i].z - c1z;

				x2 = coords2[i].x - c2x;
				y2 = coords2[i].y - c2y;
				z2 = coords2[i].z - c2z;

				g1 += x1 * x1 + y1 * y1 + z1 * z1;
				g2 += x2 * x2 + y2 * y2 + z2 * z2;

				Sxx += x1 * x2;
				Sxy += x1 * y2;
				Sxz += x1 * z2;

				Syx += y1 * x2;
				Syy += y1 * y2;
				Syz += y1 * z2;

				Szx += z1 * x2;
				Szy += z1 * y2;
				Szz += z1 * z2;
			}
			wsum = coords1.length;
		}

		this.Sxx = Sxx;
		this.Sxy = Sxy;
		this.Sxz = Sxz;
		this.Syx = Syx;
		this.Syy = Syy;
		this.Syz = Syz;
		this.Szx = Szx;
		this.Szy = Szy;
		this.Szz = Szz;
		e0 = (g1 + g2) * 0.5;
	}

	private int calcRmsd(double len) {
		double Sxx2 = Sxx * Sxx;
		double Syy2 = Syy * Syy;
		double Szz2 = Szz * Szz;

		double Sxy2 = Sxy * Sxy;
		double Syz2 = Syz * Syz;
		double Sxz2 = Sxz * Sxz;

		double Syx2 = Syx * Syx;
		double Szy2 = Szy * Szy;
		double Szx2 = Szx * Szx;

		double SyzSzymSyySzz2 = 2.0 * (Syz * Szy - Syy * Szz);
		double Sxx2Syy2Szz2Syz2Szy2 = Syy2 + Szz2 - Sxx2 + Syz2 + Szy2;

		double c2 = -2.0 * (Sxx2 + Syy2 + Szz2 + Sxy2 + Syx2 + Sxz2 + Szx2 + Syz2 + Szy2);
		double c1 = 8.0 * (Sxx * Syz * Szy + Syy * Szx * Sxz + Szz * Sxy * Syx - Sxx * Syy * Szz - Syz * Szx * Sxy
				- Szy * Syx * Sxz);

		SxzpSzx = Sxz + Szx;
		SyzpSzy = Syz + Szy;
		SxypSyx = Sxy + Syx;
		SyzmSzy = Syz - Szy;
		SxzmSzx = Sxz - Szx;
		SxymSyx = Sxy - Syx;
		SxxpSyy = Sxx + Syy;
		SxxmSyy = Sxx - Syy;

		double Sxy2Sxz2Syx2Szx2 = Sxy2 + Sxz2 - Syx2 - Szx2;

		double c0 = Sxy2Sxz2Syx2Szx2 * Sxy2Sxz2Syx2Szx2
				+ (Sxx2Syy2Szz2Syz2Szy2 + SyzSzymSyySzz2) * (Sxx2Syy2Szz2Syz2Szy2 - SyzSzymSyySzz2)
				+ (-(SxzpSzx) * (SyzmSzy) + (SxymSyx) * (SxxmSyy - Szz))
						* (-(SxzmSzx) * (SyzpSzy) + (SxymSyx) * (SxxmSyy + Szz))
				+ (-(SxzpSzx) * (SyzpSzy) - (SxypSyx) * (SxxpSyy - Szz))
						* (-(SxzmSzx) * (SyzmSzy) - (SxypSyx) * (SxxpSyy + Szz))
				+ (+(SxypSyx) * (SyzpSzy) + (SxzpSzx) * (SxxmSyy + Szz))
						* (-(SxymSyx) * (SyzmSzy) + (SxzpSzx) * (SxxpSyy + Szz))
				+ (+(SxypSyx) * (SyzmSzy) + (SxzmSzx) * (SxxmSyy - Szz))
						* (-(SxymSyx) * (SyzpSzy) + (SxzmSzx) * (SxxpSyy - Szz));

		mxEigenV = e0;

		if (e0 == 0) {
			/*
			 * All centred points are at the origin (e.g. a single point):
			 * the RMSD is 0 and any rotation is optimal. Newton would divide
			 * 0 by 0 here.
			 */
			rmsd = 0;
			return 1;
		}

		final int maxIterations = 50;
		boolean converged = false;
		int i;
		for (i = 1; i <= maxIterations; ++i) {
			double oldg = mxEigenV;
			double x2 = mxEigenV * mxEigenV;
			double b = (x2 + c2) * mxEigenV;
			double a = b + c1;
			double fprime = 2.0 * x2 * mxEigenV + b + a;
			if (fprime == 0) {
				/*
				 * Exactly at a double root, e.g. identical collinear points:
				 * the polynomial is 0 too, and Newton would divide 0 by 0.
				 */
				converged = true;
				break;
			}
			double delta = (a * mxEigenV + c0) / fprime;
			mxEigenV -= delta;

			if (Math.abs(mxEigenV - oldg) < Math.abs(eval_prec * mxEigenV)) {
				converged = true;
				break;
			}
		}

		if (converged) {
			logger.debug("{} iterations needed!", i);
		} else {
			logger.warn("Eigenvalue did not converge in {} iterations", maxIterations);
		}

		/*
		 * the fabs() is to guard against extremely small, but *negative*
		 * numbers due to floating point error
		 */
		rmsd = Math.sqrt(Math.abs(2.0 * (e0 - mxEigenV) / len));

		return 1;
	}

	/**
	 * Sets {@link #rotmat} to the Kabsch rotation for the current inner
	 * product matrix, from its SVD S = U W V<sup>T</sup>: R = U D V<sup>T</sup>,
	 * with D = diag(1, 1, det(U V<sup>T</sup>)) so that R is not a reflection.
	 */
	private void kabschRotation() {
		Matrix s = new Matrix(new double[][] {
				{ Sxx, Sxy, Sxz },
				{ Syx, Syy, Syz },
				{ Szx, Szy, Szz } });
		SingularValueDecomposition svd = s.svd();
		Matrix u = svd.getU();
		Matrix v = svd.getV();
		if (u.times(v.transpose()).det() < 0) {
			for (int i = 0; i < 3; i++)
				u.set(i, 2, -u.get(i, 2));
		}
		Matrix r = u.times(v.transpose());
		rotmat.m00 = r.get(0, 0); rotmat.m01 = r.get(0, 1); rotmat.m02 = r.get(0, 2);
		rotmat.m10 = r.get(1, 0); rotmat.m11 = r.get(1, 1); rotmat.m12 = r.get(1, 2);
		rotmat.m20 = r.get(2, 0); rotmat.m21 = r.get(2, 1); rotmat.m22 = r.get(2, 2);
	}

	private int calcRotationMatrix() {
		double a11 = SxxpSyy + Szz - mxEigenV;
		double a12 = SyzmSzy;
		double a13 = -SxzmSzx;
		double a14 = SxymSyx;
		double a21 = SyzmSzy;
		double a22 = SxxmSyy - Szz - mxEigenV;
		double a23 = SxypSyx;
		double a24 = SxzpSzx;
		double a31 = a13;
		double a32 = a23;
		double a33 = Syy - Sxx - Szz - mxEigenV;
		double a34 = SyzpSzy;
		double a41 = a14;
		double a42 = a24;
		double a43 = a34;
		double a44 = Szz - SxxpSyy - mxEigenV;
		double a3344_4334 = a33 * a44 - a43 * a34;
		double a3244_4234 = a32 * a44 - a42 * a34;
		double a3243_4233 = a32 * a43 - a42 * a33;
		double a3143_4133 = a31 * a43 - a41 * a33;
		double a3144_4134 = a31 * a44 - a41 * a34;
		double a3142_4132 = a31 * a42 - a41 * a32;
		double q1 = a22 * a3344_4334 - a23 * a3244_4234 + a24 * a3243_4233;
		double q2 = -a21 * a3344_4334 + a23 * a3144_4134 - a24 * a3143_4133;
		double q3 = a21 * a3244_4234 - a22 * a3144_4134 + a24 * a3142_4132;
		double q4 = -a21 * a3243_4233 + a22 * a3143_4133 - a23 * a3142_4132;

		/*
		 * The columns of the adjoint scale like mxEigenV^3, so compare their
		 * squared norm with evec_prec relative to mxEigenV^6. An absolute
		 * threshold (as in the original qcprot.c) cannot tell a valid column
		 * from rounding noise once coordinates are large: when a component of
		 * the optimal quaternion is exactly 0 (e.g. an exact 2-fold, as in
		 * symmetry detection), its column is pure noise but can still be above
		 * any fixed threshold.
		 */
		double minQsqr = mxEigenV * mxEigenV * mxEigenV;
		minQsqr *= minQsqr * evec_prec;
		double qsqr = q1 * q1 + q2 * q2 + q3 * q3 + q4 * q4;

		/*
		 * The following code tries to calculate another column in the adjoint
		 * matrix when the norm of the current column is too small. Usually this
		 * commented block will never be activated. To be absolutely safe this
		 * should be uncommented, but it is most likely unnecessary.
		 */
		if (qsqr <= minQsqr) {
			q1 = a12 * a3344_4334 - a13 * a3244_4234 + a14 * a3243_4233;
			q2 = -a11 * a3344_4334 + a13 * a3144_4134 - a14 * a3143_4133;
			q3 = a11 * a3244_4234 - a12 * a3144_4134 + a14 * a3142_4132;
			q4 = -a11 * a3243_4233 + a12 * a3143_4133 - a13 * a3142_4132;
			qsqr = q1 * q1 + q2 * q2 + q3 * q3 + q4 * q4;

			if (qsqr <= minQsqr) {
				double a1324_1423 = a13 * a24 - a14 * a23, a1224_1422 = a12 * a24 - a14 * a22;
				double a1223_1322 = a12 * a23 - a13 * a22, a1124_1421 = a11 * a24 - a14 * a21;
				double a1123_1321 = a11 * a23 - a13 * a21, a1122_1221 = a11 * a22 - a12 * a21;

				q1 = a42 * a1324_1423 - a43 * a1224_1422 + a44 * a1223_1322;
				q2 = -a41 * a1324_1423 + a43 * a1124_1421 - a44 * a1123_1321;
				q3 = a41 * a1224_1422 - a42 * a1124_1421 + a44 * a1122_1221;
				q4 = -a41 * a1223_1322 + a42 * a1123_1321 - a43 * a1122_1221;
				qsqr = q1 * q1 + q2 * q2 + q3 * q3 + q4 * q4;

				if (qsqr <= minQsqr) {
					q1 = a32 * a1324_1423 - a33 * a1224_1422 + a34 * a1223_1322;
					q2 = -a31 * a1324_1423 + a33 * a1124_1421 - a34 * a1123_1321;
					q3 = a31 * a1224_1422 - a32 * a1124_1421 + a34 * a1122_1221;
					q4 = -a31 * a1223_1322 + a32 * a1123_1321 - a33 * a1122_1221;
					qsqr = q1 * q1 + q2 * q2 + q3 * q3 + q4 * q4;

					if (qsqr <= minQsqr) {
						/*
						 * All adjoint columns vanish: the largest eigenvalue
						 * is degenerate, e.g. when the centred points are
						 * collinear (always for two points). Fall back to the
						 * Kabsch rotation, as Biopython's QCP does. The
						 * original qcprot.c returned the identity here, which
						 * is not optimal.
						 */
						if (e0 == 0)
							rotmat.setIdentity(); // no points away from the centroid
						else
							kabschRotation();
						return 0;
					}
				}
			}
		}

		double normq = Math.sqrt(qsqr);
		q1 /= normq;
		q2 /= normq;
		q3 /= normq;
		q4 /= normq;

		if (logger.isDebugEnabled())
			logger.debug("q: {} {} {} {}", q1, q2, q3, q4);

		double a2 = q1 * q1;
		double x2 = q2 * q2;
		double y2 = q3 * q3;
		double z2 = q4 * q4;

		double xy = q2 * q3;
		double az = q1 * q4;
		double zx = q4 * q2;
		double ay = q1 * q3;
		double yz = q3 * q4;
		double ax = q1 * q2;

		rotmat.m00 = a2 + x2 - y2 - z2;
		rotmat.m01 = 2 * (xy + az);
		rotmat.m02 = 2 * (zx - ay);

		rotmat.m10 = 2 * (xy - az);
		rotmat.m11 = a2 - x2 + y2 - z2;
		rotmat.m12 = 2 * (yz + ax);

		rotmat.m20 = 2 * (zx + ay);
		rotmat.m21 = 2 * (yz - ax);
		rotmat.m22 = a2 - x2 - y2 + z2;

		return 1;
	}

	@Override
	public double getRmsd(Point3d[] fixed, Point3d[] moved) {
		set(moved, fixed);
		return getRmsd();
	}

	@Override
	public Matrix4d superpose(Point3d[] fixed, Point3d[] moved) {
		set(moved, fixed);
		getRotationMatrix();
		if (!centered) {
			calcTransformation();
		} else {
			transformation.set(rotmat);
		}
		return transformation;
	}

	/**
	 * RMSD of the first n points of two coordinate arrays after optimal
	 * superposition. Unlike {@link #getRmsd(Point3d[], Point3d[])}, this
	 * needs no Point3d objects, which matters when it is called many times
	 * on small point sets.
	 *
	 * @param fixed
	 *            coordinates fixed[i][0..2] of the reference points
	 * @param moved
	 *            coordinates moved[i][0..2] of the points to superpose
	 * @param n
	 *            number of points to use, from the start of each array
	 * @return the RMSD
	 * @since 7.5.0
	 */
	public double getRmsd(double[][] fixed, double[][] moved, int n) {
		setAndCalcRmsd(moved, fixed, n);
		return rmsd;
	}

	/**
	 * Superposition of the first n points of moved onto the first n points of
	 * fixed. Unlike {@link #superpose(Point3d[], Point3d[])}, this needs no
	 * Point3d objects, which matters when it is called many times on small
	 * point sets. To get both the RMSD and the superposition, call
	 * {@link #getRmsd(double[][], double[][], int)} and then
	 * {@link #superposeAfterRmsd()}.
	 *
	 * @param fixed
	 *            coordinates fixed[i][0..2] of the reference points
	 * @param moved
	 *            coordinates moved[i][0..2] of the points to superpose
	 * @param n
	 *            number of points to use, from the start of each array
	 * @return transformation matrix to superpose moved onto fixed. The same
	 *         Matrix4d instance is returned by each call.
	 * @since 7.5.0
	 */
	public Matrix4d superpose(double[][] fixed, double[][] moved, int n) {
		setAndCalcRmsd(moved, fixed, n);
		getRotationMatrix();
		if (!centered) {
			calcTransformation();
		} else {
			transformation.set(rotmat);
		}
		return transformation;
	}

	/**
	 * The double[][] counterpart of {@link #set(Point3d[], Point3d[])}
	 * followed by {@link #calcRmsd(Point3d[], Point3d[])}, unweighted.
	 */
	private void setAndCalcRmsd(double[][] x, double[][] y, int n) {
		this.x = null;
		this.y = null;
		this.weight = null;
		transformationCalculated = false;

		if (centered) {
			xcx = xcy = xcz = 0;
			ycx = ycy = ycz = 0;
		} else {
			// same arithmetic as CalcPoint.centroid
			double sx = 0, sy = 0, sz = 0, tx = 0, ty = 0, tz = 0;
			for (int i = 0; i < n; i++) {
				sx += x[i][0];
				sy += x[i][1];
				sz += x[i][2];
				tx += y[i][0];
				ty += y[i][1];
				tz += y[i][2];
			}
			double s = 1.0 / n;
			xcx = sx * s;
			xcy = sy * s;
			xcz = sz * s;
			ycx = tx * s;
			ycy = ty * s;
			ycz = tz * s;
		}

		// same as the unweighted innerProduct(y, x, ...)
		double g1 = 0.0, g2 = 0.0;
		double Sxx = 0, Sxy = 0, Sxz = 0;
		double Syx = 0, Syy = 0, Syz = 0;
		double Szx = 0, Szy = 0, Szz = 0;
		for (int i = 0; i < n; i++) {
			double[] a = y[i];
			double[] b = x[i];
			double x1 = a[0] - ycx;
			double y1 = a[1] - ycy;
			double z1 = a[2] - ycz;

			double x2 = b[0] - xcx;
			double y2 = b[1] - xcy;
			double z2 = b[2] - xcz;

			g1 += x1 * x1 + y1 * y1 + z1 * z1;
			g2 += x2 * x2 + y2 * y2 + z2 * z2;

			Sxx += x1 * x2;
			Sxy += x1 * y2;
			Sxz += x1 * z2;

			Syx += y1 * x2;
			Syy += y1 * y2;
			Syz += y1 * z2;

			Szx += z1 * x2;
			Szy += z1 * y2;
			Szz += z1 * z2;
		}
		this.Sxx = Sxx;
		this.Sxy = Sxy;
		this.Sxz = Sxz;
		this.Syx = Syx;
		this.Syy = Syy;
		this.Syz = Syz;
		this.Szx = Szx;
		this.Szy = Szy;
		this.Szz = Szz;
		wsum = n;
		e0 = (g1 + g2) * 0.5;

		calcRmsd(wsum);
		rmsdCalculated = true;
	}

	/**
	 * @param fixed
	 * @param moved
	 * @param weight
	 *            array of weights for each equivalent point position
	 * @return weighted RMSD.
	 */
	public double getWeightedRmsd(Point3d[] fixed, Point3d[] moved, double[] weight) {
		set(moved, fixed, weight);
		return getRmsd();
	}

	/**
	 * The QCP method can be used as a two-step calculation: first compute the
	 * RMSD (fast) and then compute the superposition.
	 * <p>
	 * This method assumes that the RMSD of two arrays of points has been
	 * already calculated using {@link #getRmsd(Point3d[], Point3d[])} method
	 * and calculates the transformation of the same two point arrays.
	 *
	 * @return transformation matrix as a Matrix4d to superpose moved onto fixed
	 *         point arrays
	 */
	public Matrix4d superposeAfterRmsd() {

		if (!rmsdCalculated) {
			throw new IllegalStateException("The RMSD was not yet calculated. Use the superpose() method instead.");
		}

		getRotationMatrix();
		if (!centered) {
			calcTransformation();
		} else {
			transformation.set(rotmat);
		}
		return transformation;
	}

}
