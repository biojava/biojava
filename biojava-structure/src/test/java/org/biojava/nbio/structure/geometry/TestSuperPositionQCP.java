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

import org.junit.Test;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import javax.vecmath.AxisAngle4d;
import javax.vecmath.Matrix4d;
import javax.vecmath.Point3d;
import javax.vecmath.Vector3d;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;

import org.apache.logging.log4j.Level;
import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.core.LogEvent;
import org.apache.logging.log4j.core.appender.AbstractAppender;
import org.apache.logging.log4j.core.config.Property;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

/**
 * Test the Quaternion-Based Characteristic Polynomial {@link SuperPositionQCP}
 * algorithm for RMSD and Superposition calculations.
 *
 * @author Aleix Lafita
 * @since 5.0.0
 *
 */
public class TestSuperPositionQCP {

	private static final Logger LOGGER = LoggerFactory.getLogger(TestSuperPosition.class);

	/**
	 * Test case proposed by Peter Rose from his observations about quaternary
	 * symmetry artifacts with the QCP algorithm.
	 */
	@Test
	public void testSymmetryQCP() {

		// Generate an array of points with symmetry
		Point3d[] set1 = new Point3d[16];
		set1[0] = new Point3d(14.065934, 47.068832, -32.895836);
		set1[1] = new Point3d(-14.065934, -47.068832, -32.895836);
		set1[2] = new Point3d(-47.068832, 14.065934, -32.895836);
		set1[3] = new Point3d(47.068832, -14.065934, -32.895836);
		set1[4] = new Point3d(-14.065934, 47.068832, 32.895836);
		set1[5] = new Point3d(14.065934, -47.068832, 32.895836);
		set1[6] = new Point3d(47.068832, 14.065934, 32.895836);
		set1[7] = new Point3d(-47.068832, -14.065934, 32.895836);
		set1[8] = new Point3d(43.813946, 22.748293, -32.14434);
		set1[9] = new Point3d(-43.813946, -22.748293, -32.14434);
		set1[10] = new Point3d(-22.748293, 43.813946, -32.14434);
		set1[11] = new Point3d(22.748293, -43.813946, -32.14434);
		set1[12] = new Point3d(-43.813946, 22.748293, 32.14434);
		set1[13] = new Point3d(43.813946, -22.748293, 32.14434);
		set1[14] = new Point3d(22.748293, 43.813946, 32.14434);
		set1[15] = new Point3d(-22.748293, -43.813946, 32.14434);

		Point3d[] set2 = CalcPoint.clonePoint3dArray(set1);

		// Use a random transformation to set2
		AxisAngle4d rotAxis = new AxisAngle4d(0.440, 0.302, 0.845, 1.570);
		Vector3d translation = new Vector3d(0.345, 2.453, 5.324);
		Matrix4d transform = new Matrix4d();
		transform.set(rotAxis);
		transform.setTranslation(translation);
		CalcPoint.transform(transform, set2);

		// Use Quaternion superposition to obtain the RMSD
		SuperPosition algorithm = new SuperPositionQuat(false);
		long quatStart = System.nanoTime();
		double quatrmsd = algorithm.getRmsd(set1, set2);
		long quatTime = (System.nanoTime() - quatStart) / 1000;

		// Use QCP algorithm to get the RMSD
		algorithm = new SuperPositionQCP(false);
		long qcpStart = System.nanoTime();
		double qcprmsd = algorithm.getRmsd(set1, set2);
		long qcpTime = (System.nanoTime() - qcpStart) / 1000;

		LOGGER.info(String.format("RMSD Symmetry: Quat time: %d us" + ", QCP time: %d us", quatTime, qcpTime));

		// Check that the returned RMSDs are equal
		assertEquals(quatrmsd, qcprmsd, 0.001);

	}

	/**
	 * Test case proposed by Peter Rose to check the alternative use of QCP,
	 * where first the RMSD is checked before obtaining the transformation
	 * matrix, in order to speed up large-scale calculations.
	 */
	@Test
	public void testAlternativeUsageQCP() {

		// Transformation applied to cloud points 1 that needs to be recovered
		// by the superposition method
		AxisAngle4d rotAxis = new AxisAngle4d(0.440, 0.302, 0.845, 1.570);
		Vector3d translation = new Vector3d(0.345, 2.453, 5.324);

		Matrix4d transform = new Matrix4d();
		transform.set(rotAxis);
		transform.setTranslation(translation);

		// Generate a random artificial array of points
		Random rnd = new Random(0);

		transform = new Matrix4d();
		transform.set(rotAxis);
		transform.setTranslation(translation);

		Point3d[] c1 = new Point3d[500];
		Point3d[] c2 = new Point3d[500];

		for (int p = 0; p < 500; p++) {

			Point3d a = new Point3d(rnd.nextInt(100), rnd.nextInt(50), rnd.nextInt(150));
			c1[p] = a;

			// Add some noise to the second point
			Point3d b = new Point3d(a.x + rnd.nextDouble(), a.y + rnd.nextDouble(), a.z + rnd.nextDouble());
			c2[p] = b;

		}

		CalcPoint.transform(transform, c1);

		SuperPositionQCP qcp = new SuperPositionQCP(false);

		// Step 1 calculate RMSD
		long start = System.nanoTime() / 1000;
		qcp.getRmsd(c1, c2);
		long rmsdTime = (System.nanoTime() / 1000 - start);

		// Step 2 Obtain the matrix after RMSD
		Matrix4d trans1 = qcp.superposeAfterRmsd();
		long trans1time = (System.nanoTime() / 1000 - start) - rmsdTime;

		// Now obtain the matrix from scratch
		Matrix4d trans2 = qcp.superpose(c1, c2);
		long trans2time = (System.nanoTime() / 1000 - start) - trans1time;

		LOGGER.info(String.format(
				"Time for RMSD: %d us, superposition after RMSD: %d us, and superposition from scratch: %d us",
				rmsdTime, trans1time, trans2time));

		// Check the results are the same
		assertTrue(trans1.epsilonEquals(trans2, 0.05));

	}

	@Test
	public void shouldHandleTwoFoldSymmetry() {
		Matrix4d operator = new Matrix4d(-1, 0, 0, 0,
				0, 1, 0, 0,
				0, 0, -1, 0,
				0, 0, 0, 1);

		// add some jitter - otherwise rotation matrix will contain NaN
		Point3d[] original = new Point3d[] { new Point3d(0, 0, 0), new Point3d(1.001, 0, 0) };
		Point3d[] transformed = new Point3d[] { new Point3d(0, 0, 0), new Point3d(-1, 0, 0) };

		SuperPosition sqcp = new SuperPositionQCP(false);

		// operator 2 is a 2-fold, trace should be == -1
		Matrix4d m = sqcp.superposeAndTransform(original, transformed);
		assertEquals(-1.0, m.m00 + m.m11 + m.m22, 0.001);
		assertEquals(0.0, CalcPoint.rmsd(original, transformed), 0.001);
	}

	/**
	 * The centered flag must be honored, both from the constructor and from
	 * setCentered: with centered=true the points are taken as they are (no
	 * translation), as the other SuperPosition implementations do.
	 */
	@Test
	public void testCenteredFlagIsHonored() {
		Random rnd = new Random(7);
		Point3d[] fixed = new Point3d[20];
		for (int i = 0; i < fixed.length; i++)
			fixed[i] = new Point3d(30 + 5 * rnd.nextGaussian(),
					-20 + 5 * rnd.nextGaussian(), 10 + 5 * rnd.nextGaussian());
		Matrix4d m = new Matrix4d();
		m.set(new AxisAngle4d(0.1, 0.7, 0.4, 0.9));
		m.setTranslation(new Vector3d(6, 2, -9));
		Point3d[] moved = CalcPoint.clonePoint3dArray(fixed);
		CalcPoint.transform(m, moved);

		Matrix4d quatCentered = new SuperPositionQuat(true).superpose(fixed, moved);
		Matrix4d quatUncentered = new SuperPositionQuat(false).superpose(fixed, moved);

		Matrix4d qcpCentered = new SuperPositionQCP(true).superpose(fixed, moved);
		assertTrue("QCP(true) differs from Quat(true):\n" + qcpCentered + quatCentered,
				qcpCentered.epsilonEquals(quatCentered, 1e-6));

		SuperPositionQCP qcp = new SuperPositionQCP(false);
		assertTrue(qcp.superpose(fixed, moved).epsilonEquals(quatUncentered, 1e-6));
		qcp.setCentered(true);
		assertTrue("setCentered(true) ignored by QCP",
				qcp.superpose(fixed, moved).epsilonEquals(quatCentered, 1e-6));
	}

	/**
	 * When the eigenvalue iteration does not converge, a warning must be
	 * logged. With an eigenvalue precision of 0 it can never converge.
	 */
	@Test
	public void testWarnsWhenEigenvalueDoesNotConverge() {
		List<String> warnings = new ArrayList<>();
		AbstractAppender appender = new AbstractAppender("capture", null, null, true, Property.EMPTY_ARRAY) {
			@Override
			public void append(LogEvent event) {
				if (event.getLevel().isMoreSpecificThan(Level.WARN))
					warnings.add(event.getMessage().getFormattedMessage());
			}
		};
		appender.start();
		org.apache.logging.log4j.core.Logger logger = (org.apache.logging.log4j.core.Logger) LogManager
				.getLogger(SuperPositionQCP.class);
		logger.addAppender(appender);
		try {
			Random rnd = new Random(1);
			Point3d[] fixed = new Point3d[10];
			Point3d[] moved = new Point3d[10];
			for (int i = 0; i < fixed.length; i++) {
				fixed[i] = new Point3d(10 * rnd.nextGaussian(), 10 * rnd.nextGaussian(), 10 * rnd.nextGaussian());
				moved[i] = new Point3d(10 * rnd.nextGaussian(), 10 * rnd.nextGaussian(), 10 * rnd.nextGaussian());
			}
			new SuperPositionQCP(false, 1e-6, 0).getRmsd(fixed, moved);
			assertEquals(1, warnings.size());

			// with the default precision it converges, and does not warn
			warnings.clear();
			new SuperPositionQCP(false).getRmsd(fixed, moved);
			assertEquals(0, warnings.size());
		} finally {
			logger.removeAppender(appender);
			appender.stop();
		}
	}

	/**
	 * The double[][] entry points must give exactly the results of the
	 * Point3d[] ones on the first n points.
	 */
	@Test
	public void testDoubleArraysMatchPoint3d() {
		Random rnd = new Random(3);
		int len = 40;
		double[][] fixed = new double[len][3];
		double[][] moved = new double[len][3];
		for (int i = 0; i < len; i++)
			for (int k = 0; k < 3; k++) {
				fixed[i][k] = 50 + 10 * rnd.nextGaussian();
				moved[i][k] = -20 + 10 * rnd.nextGaussian();
			}
		for (boolean centered : new boolean[] { false, true }) {
			for (int n : new int[] { 3, 4, 7, 20, len }) {
				Point3d[] pf = new Point3d[n];
				Point3d[] pm = new Point3d[n];
				for (int i = 0; i < n; i++) {
					pf[i] = new Point3d(fixed[i]);
					pm[i] = new Point3d(moved[i]);
				}
				SuperPositionQCP ref = new SuperPositionQCP(centered);
				double rmsd = ref.getRmsd(pf, pm);
				Matrix4d m = new Matrix4d(ref.superpose(pf, pm));

				SuperPositionQCP qcp = new SuperPositionQCP(centered);
				assertEquals(rmsd, qcp.getRmsd(fixed, moved, n), 0.0);
				assertEquals(m, qcp.superposeAfterRmsd());
				assertEquals(m, qcp.superpose(fixed, moved, n));
			}
		}
	}

	/**
	 * superposeAfterRmsd() must give the same transformation each time it is
	 * called, and the same as superpose().
	 */
	@Test
	public void testSuperposeAfterRmsdIsRepeatable() {
		Random rnd = new Random(5);
		Point3d[] fixed = new Point3d[25];
		for (int i = 0; i < fixed.length; i++)
			fixed[i] = new Point3d(40 + 8 * rnd.nextGaussian(), -15 + 8 * rnd.nextGaussian(),
					25 + 8 * rnd.nextGaussian());
		Matrix4d m = new Matrix4d();
		m.set(new AxisAngle4d(0.3, -0.2, 0.9, 1.2));
		m.setTranslation(new Vector3d(-7, 11, 4));
		Point3d[] moved = CalcPoint.clonePoint3dArray(fixed);
		CalcPoint.transform(m, moved);

		Matrix4d expected = new Matrix4d(new SuperPositionQCP(false).superpose(fixed, moved));

		SuperPositionQCP qcp = new SuperPositionQCP(false);
		qcp.getRmsd(fixed, moved);
		Matrix4d first = new Matrix4d(qcp.superposeAfterRmsd());
		Matrix4d second = new Matrix4d(qcp.superposeAfterRmsd());
		assertTrue("first:\n" + first + "expected:\n" + expected, first.epsilonEquals(expected, 1e-12));
		assertTrue("second:\n" + second + "expected:\n" + expected, second.epsilonEquals(expected, 1e-12));
	}

	/**
	 * An unweighted call after a weighted call on the same instance must not
	 * reuse the weights of the earlier call.
	 */
	@Test
	public void testUnweightedCallAfterWeightedCall() {
		Random rnd = new Random(11);
		int n = 30;
		Point3d[] fixed = new Point3d[n];
		Point3d[] moved = new Point3d[n];
		double[] weights = new double[n];
		for (int i = 0; i < n; i++) {
			fixed[i] = new Point3d(10 * rnd.nextGaussian(), 10 * rnd.nextGaussian(), 10 * rnd.nextGaussian());
			moved[i] = new Point3d(fixed[i].x + rnd.nextGaussian(), fixed[i].y + rnd.nextGaussian(),
					fixed[i].z + rnd.nextGaussian());
			weights[i] = rnd.nextDouble();
		}

		double expectedRmsd = new SuperPositionQCP(false).getRmsd(fixed, moved);
		Matrix4d expected = new Matrix4d(new SuperPositionQCP(false).superpose(fixed, moved));

		SuperPositionQCP qcp = new SuperPositionQCP(false);
		qcp.getWeightedRmsd(fixed, moved, weights);
		assertEquals(expectedRmsd, qcp.getRmsd(fixed, moved), 1e-12);

		qcp.weightedSuperpose(fixed, moved, weights);
		assertTrue(expected.epsilonEquals(qcp.superpose(fixed, moved), 1e-12));
	}

	/**
	 * Centred collinear points (always the case for two points) make the
	 * largest eigenvalue degenerate. QCP must still find an optimal
	 * superposition, as good as the one from {@link SuperPositionQuat}.
	 */
	@Test
	public void testCollinearPointsAreSuperposedOptimally() {
		Random rnd = new Random(11);
		for (int n = 2; n <= 5; n++) {
			for (int t = 0; t < 50; t++) {
				Vector3d d1 = new Vector3d(rnd.nextGaussian(), rnd.nextGaussian(), rnd.nextGaussian());
				Vector3d d2 = new Vector3d(rnd.nextGaussian(), rnd.nextGaussian(), rnd.nextGaussian());
				Point3d[] fixed = new Point3d[n];
				Point3d[] moved = new Point3d[n];
				for (int i = 0; i < n; i++) {
					double u = 4 * rnd.nextGaussian(), v = 4 * rnd.nextGaussian();
					fixed[i] = new Point3d(10 + u * d1.x, u * d1.y, u * d1.z);
					moved[i] = new Point3d(-5 + v * d2.x, v * d2.y, 3 + v * d2.z);
				}
				double qcp = achievedRmsd(fixed, moved, new SuperPositionQCP(false).superpose(fixed, moved));
				double quat = achievedRmsd(fixed, moved, new SuperPositionQuat(false).superpose(fixed, moved));
				assertEquals("n=" + n, quat, qcp, 1e-5);
			}
		}
	}

	/**
	 * A single point: the RMSD is 0 and the superposition is a pure
	 * translation, not NaN.
	 */
	@Test
	public void testSinglePoint() {
		Point3d[] fixed = { new Point3d(10.92, -2.963, 0.07) };
		Point3d[] moved = { new Point3d(-5.474, 67.332, 10.289) };
		SuperPositionQCP qcp = new SuperPositionQCP(false);
		assertEquals(0.0, qcp.getRmsd(fixed, moved), 0.0);
		Matrix4d m = qcp.superpose(fixed, moved);
		Matrix4d expected = new Matrix4d();
		expected.setIdentity();
		expected.setTranslation(new Vector3d(10.92 + 5.474, -2.963 - 67.332, 0.07 - 10.289));
		assertTrue(m.toString(), expected.epsilonEquals(m, 1e-12));
	}

	/**
	 * Identical collinear points: Newton starts exactly on a double root of
	 * the characteristic polynomial. The RMSD must be 0, not NaN, and the
	 * superposition must be exact (any rotation about the line is).
	 */
	@Test
	public void testIdenticalCollinearPoints() {
		Point3d[] fixed = new Point3d[20];
		Point3d[] moved = new Point3d[20];
		for (int i = 0; i < fixed.length; i++) {
			fixed[i] = new Point3d(i, 0, 0);
			moved[i] = new Point3d(i, 0, 0);
		}
		SuperPositionQCP qcp = new SuperPositionQCP(false);
		assertEquals(0.0, qcp.getRmsd(fixed, moved), 1e-12);
		Matrix4d m = qcp.superpose(fixed, moved);
		assertEquals(m.toString(), 0.0, achievedRmsd(fixed, moved, m), 1e-12);
	}

	/**
	 * Symmetry detection superposes the repeats of an exact 2-fold onto each
	 * other in both directions (A,B onto B,A). The inner product matrix is
	 * then symmetric, the optimal quaternion has a zero component and its
	 * adjoint column is pure rounding noise. QCP must not pick it.
	 */
	@Test
	public void testSwappedRepeatsOfTwoFold() {
		Random rnd = new Random(5);
		int n = 50;
		Matrix4d twoFold = new Matrix4d();
		twoFold.set(new AxisAngle4d(0.3, -0.8, 0.5, Math.PI));
		twoFold.setTranslation(new Vector3d(40, -10, 25));
		Point3d[] fixed = new Point3d[2 * n];
		Point3d[] moved = new Point3d[2 * n];
		double x = 30, y = -5, z = 12;
		for (int i = 0; i < n; i++) {
			x += 2.2 * rnd.nextGaussian();
			y += 2.2 * rnd.nextGaussian();
			z += 2.2 * rnd.nextGaussian();
			Point3d a = new Point3d(x, y, z);
			Point3d b = new Point3d(a);
			twoFold.transform(b);
			b.add(new Point3d(rnd.nextGaussian(), rnd.nextGaussian(), rnd.nextGaussian()));
			fixed[i] = a;
			moved[i] = b;
			fixed[n + i] = new Point3d(b);
			moved[n + i] = new Point3d(a);
		}
		double qcp = achievedRmsd(fixed, moved, new SuperPositionQCP(false).superpose(fixed, moved));
		double quat = achievedRmsd(fixed, moved, new SuperPositionQuat(false).superpose(fixed, moved));
		assertEquals(quat, qcp, 1e-9);
	}

	private static double achievedRmsd(Point3d[] fixed, Point3d[] moved, Matrix4d m) {
		double s = 0;
		for (int i = 0; i < fixed.length; i++) {
			Point3d p = new Point3d(moved[i]);
			m.transform(p);
			s += p.distanceSquared(fixed[i]);
		}
		return Math.sqrt(s / fixed.length);
	}
}
