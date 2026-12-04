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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.concurrent.Callable;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;

import javax.vecmath.AxisAngle4d;
import javax.vecmath.Matrix4d;
import javax.vecmath.Point3d;
import javax.vecmath.Vector3d;

import org.junit.jupiter.api.Test;

/**
 * Tests for the static {@link SuperPositions} helpers.
 */
public class TestSuperPositions {

	/**
	 * Concurrent callers of {@link SuperPositions#superpose} and
	 * {@link SuperPositions#superposeAtOrigin} must not affect each other's
	 * results.
	 */
	@Test
	public void testConcurrentCentredAndUncentred() throws Exception {
		Random rnd = new Random(42);
		Point3d[] fixed = new Point3d[50];
		for (int i = 0; i < fixed.length; i++) {
			// far from the origin, so treating them as centred is very wrong
			fixed[i] = new Point3d(100 + 10 * rnd.nextGaussian(),
					-50 + 10 * rnd.nextGaussian(), 30 + 10 * rnd.nextGaussian());
		}
		Matrix4d m = new Matrix4d();
		m.set(new AxisAngle4d(0.3, 0.5, 0.8, 1.2));
		m.setTranslation(new Vector3d(4, -7, 12));
		Point3d[] moved = CalcPoint.clonePoint3dArray(fixed);
		CalcPoint.transform(m, moved);

		Point3d[] fixedCentred = CalcPoint.clonePoint3dArray(fixed);
		Point3d[] movedCentred = CalcPoint.clonePoint3dArray(moved);
		CalcPoint.center(fixedCentred);
		CalcPoint.center(movedCentred);

		Matrix4d expected = new SuperPositionQuat(false).superpose(fixed, moved);
		Matrix4d expectedCentred = new SuperPositionQuat(true).superpose(fixedCentred, movedCentred);

		int nThreads = 8;
		int iterations = 5000;
		ExecutorService pool = Executors.newFixedThreadPool(nThreads);
		CountDownLatch start = new CountDownLatch(1);
		List<Future<Integer>> futures = new ArrayList<>();
		for (int t = 0; t < nThreads; t++) {
			boolean centred = t % 2 == 0;
			futures.add(pool.submit((Callable<Integer>) () -> {
				start.await();
				int wrong = 0;
				for (int i = 0; i < iterations; i++) {
					Matrix4d result = centred
							? SuperPositions.superposeAtOrigin(fixedCentred, movedCentred)
							: SuperPositions.superpose(fixed, moved);
					if (!result.epsilonEquals(centred ? expectedCentred : expected, 1e-6))
						wrong++;
				}
				return wrong;
			}));
		}
		start.countDown();
		int wrong = 0;
		for (Future<Integer> f : futures)
			wrong += f.get();
		pool.shutdown();
		assertTrue(pool.awaitTermination(1, TimeUnit.MINUTES));

		assertEquals(0, wrong, "superpositions affected by concurrent calls");
	}
}
