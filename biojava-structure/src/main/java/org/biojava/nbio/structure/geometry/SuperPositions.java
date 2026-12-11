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

import java.util.function.Function;

import javax.vecmath.Matrix4d;
import javax.vecmath.Point3d;

/**
 * SuperPositions is a Class that provides static helper methods and an easy
 * access to the whole family of {@link SuperPosition} algorithms.
 * <p>
 * By default each call uses a new {@link SuperPositionQuat}, so the methods
 * are thread-safe. If a different algorithm is set with
 * {@link #setDefaultSuperPosition(SuperPositionAbstract)}, that single
 * instance is shared and calls using it are serialized.
 *
 * @author Aleix Lafita
 * @since 5.0.0
 *
 */
public class SuperPositions {

	/** User-provided algorithm instance, or null to use the default. */
	private static volatile SuperPositionAbstract superposer = null;

	/** Prevent instantiation */
	private SuperPositions(){}

	/**
	 * Use the {@link SuperPosition#superpose(Point3d[], Point3d[])} method of
	 * the default static SuperPosition algorithm contained in this Class.
	 */
	public static Matrix4d superpose(Point3d[] fixed, Point3d[] moved) {
		return run(false, sp -> sp.superpose(fixed, moved));
	}

	/**
	 * Use the {@link SuperPosition#superpose(Point3d[], Point3d[])} method of
	 * the default static SuperPosition algorithm contained in this Class,
	 * assuming that the point arrays are centered at the origin.
	 */
	public static Matrix4d superposeAtOrigin(Point3d[] fixed, Point3d[] moved) {
		return run(true, sp -> sp.superpose(fixed, moved));
	}

	/**
	 * Use the {@link SuperPosition#superposeAndTransform(Point3d[], Point3d[])}
	 * method of the default static SuperPosition algorithm contained in this
	 * Class.
	 */
	public static Matrix4d superposeAndTransform(Point3d[] fixed,
			Point3d[] moved) {
		return run(false, sp -> sp.superposeAndTransform(fixed, moved));
	}

	/**
	 * Use the {@link SuperPosition#superposeAndTransform(Point3d[], Point3d[])}
	 * method of the default static SuperPosition algorithm contained in this
	 * Class, assuming that the point arrays are centered at the origin.
	 */
	public static Matrix4d superposeAndTransformAtOrigin(Point3d[] fixed,
			Point3d[] moved) {
		return run(true, sp -> sp.superposeAndTransform(fixed, moved));
	}

	/**
	 * Use the {@link SuperPosition#getRmsd(Point3d[], Point3d[])} method of the
	 * default static SuperPosition algorithm contained in this Class.
	 */
	public static double getRmsd(Point3d[] fixed, Point3d[] moved) {
		return run(false, sp -> sp.getRmsd(fixed, moved));
	}

	/**
	 * Use the {@link SuperPosition#getRmsd(Point3d[], Point3d[])} method of the
	 * default static SuperPosition algorithm contained in this Class, assuming
	 * that the point arrays are centered at the origin.
	 */
	public static double getRmsdAtOrigin(Point3d[] fixed, Point3d[] moved) {
		return run(true, sp -> sp.getRmsd(fixed, moved));
	}

	/**
	 * Set the algorithm used by the static methods of this class. The given
	 * instance is shared by all callers, so calls are serialized on it. Pass
	 * null to go back to the default (a new {@link SuperPositionQuat} per
	 * call).
	 * <p>
	 * Some algorithms, such as {@link SuperPositionQCP}, return the same
	 * Matrix4d instance from every call, which the next call overwrites.
	 * Callers of this class that keep a returned matrix would then see it
	 * change.
	 */
	public static void setDefaultSuperPosition(SuperPositionAbstract defaultAlgorithm) {
		superposer = defaultAlgorithm;
	}

	private static <T> T run(boolean centered, Function<SuperPositionAbstract, T> op) {
		SuperPositionAbstract sp = superposer;
		if (sp == null)
			return op.apply(new SuperPositionQuat(centered));
		synchronized (sp) {
			sp.setCentered(centered);
			return op.apply(sp);
		}
	}
}
