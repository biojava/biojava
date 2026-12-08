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
package org.biojava.nbio.structure.align.util;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import javax.vecmath.AxisAngle4d;
import javax.vecmath.Matrix4d;
import javax.vecmath.Vector3d;

import org.biojava.nbio.structure.Atom;
import org.biojava.nbio.structure.AtomImpl;
import org.biojava.nbio.structure.Calc;
import org.biojava.nbio.structure.StructureException;
import org.biojava.nbio.structure.align.model.AFPChain;
import org.biojava.nbio.structure.jama.Matrix;
import org.junit.jupiter.api.Test;

public class AlignmentToolsTest {

	/** Non-planar points so each block's superposition is unique. */
	private static final double[][] COORDS = {
			{0, 0, 0}, {3.8, 0, 0}, {3.8, 3.8, 0}, {0, 3.8, 2.5},
			{10, 1, 2}, {13, 2, 1}, {12, 5, 4}, {9, 4, 7},
	};

	/**
	 * Two blocks whose ca2 copies are moved by different rigid-body
	 * transformations. After {@link AlignmentTools#updateSuperposition},
	 * the rotation/shift stored for each block must superpose that block's
	 * ca2 atoms onto ca1 exactly.
	 */
	@Test
	public void testUpdateSuperpositionPerBlockTransformations() throws StructureException {
		Atom[] ca1 = atoms(COORDS);
		Atom[] ca2 = atoms(COORDS);
		Matrix4d m1 = transform(new AxisAngle4d(0.2, 0.9, 0.1, 1.1), new Vector3d(5, -3, 2));
		Matrix4d m2 = transform(new AxisAngle4d(0.7, -0.3, 0.5, 2.4), new Vector3d(-8, 4, 11));
		Calc.transform(new Atom[] {ca2[0], ca2[1], ca2[2], ca2[3]}, m1);
		Calc.transform(new Atom[] {ca2[4], ca2[5], ca2[6], ca2[7]}, m2);

		AFPChain afpChain = twoBlockChain(8, 8);

		AlignmentTools.updateSuperposition(afpChain, ca1, ca2);

		assertEquals(0.0, afpChain.getBlockRmsd()[0], 1e-6);
		assertEquals(0.0, afpChain.getBlockRmsd()[1], 1e-6);

		Matrix[] rots = afpChain.getBlockRotationMatrix();
		Atom[] shifts = afpChain.getBlockShiftVector();
		for (int block = 0; block < 2; block++) {
			for (int i = 0; i < 4; i++) {
				int pos = block * 4 + i;
				Atom moved = (Atom) ca2[pos].clone();
				Calc.rotate(moved, rots[block]);
				Calc.shift(moved, shifts[block]);
				assertEquals(0.0, Calc.getDistance(ca1[pos], moved), 1e-6,
						"block " + block + " atom " + i + " not superposed");
			}
		}
	}

	/**
	 * When the stored optLength is larger than the number of aligned pairs in
	 * optAln (e.g. an AFPChain rebuilt from an old XML file), the alignment is
	 * still superposed using the pairs that are actually present.
	 */
	@Test
	public void testUpdateSuperpositionInconsistentOptLength() throws StructureException {
		Atom[] ca1 = atoms(COORDS);
		Atom[] ca2 = atoms(COORDS);
		Matrix4d m = transform(new AxisAngle4d(0.2, 0.9, 0.1, 1.1), new Vector3d(5, -3, 2));
		Calc.transform(ca2, m);

		AFPChain afpChain = twoBlockChain(8, 8);
		afpChain.setOptLength(10); // stale: optAln holds only 8 pairs

		AlignmentTools.updateSuperposition(afpChain, ca1, ca2);

		assertEquals(0.0, afpChain.getTotalRmsdOpt(), 1e-6);
	}

	private static AFPChain twoBlockChain(int len1, int len2) {
		AFPChain afpChain = new AFPChain("test");
		afpChain.setCa1Length(len1);
		afpChain.setCa2Length(len2);
		afpChain.setBlockNum(2);
		afpChain.setOptLen(new int[] {4, 4});
		afpChain.setOptLength(8);
		afpChain.setOptAln(new int[][][] {
				{{0, 1, 2, 3}, {0, 1, 2, 3}},
				{{4, 5, 6, 7}, {4, 5, 6, 7}},
		});
		return afpChain;
	}

	private static Matrix4d transform(AxisAngle4d rot, Vector3d shift) {
		Matrix4d m = new Matrix4d();
		m.set(rot);
		m.setTranslation(shift);
		return m;
	}

	private static Atom[] atoms(double[][] coords) {
		Atom[] atoms = new Atom[coords.length];
		for (int i = 0; i < coords.length; i++) {
			atoms[i] = new AtomImpl();
			atoms[i].setCoords(coords[i].clone());
		}
		return atoms;
	}

	/**
	 * The concise string must not depend on the iteration order of the input
	 * map (issue #907).
	 */
	@Test
	public void testConciseAlignmentStringIsDeterministic() {
		// 1 and 5 fall in the same bucket of a small HashMap, so a HashMap copy
		// iterates them in insertion order
		Map<Integer, Integer> forward = new LinkedHashMap<>();
		forward.put(1, 2);
		forward.put(5, 6);
		Map<Integer, Integer> backward = new LinkedHashMap<>();
		backward.put(5, 6);
		backward.put(1, 2);

		assertEquals("1>2 5>6", AlignmentTools.toConciseAlignmentString(forward));
		assertEquals("1>2 5>6", AlignmentTools.toConciseAlignmentString(backward));
	}

	@Test
	public void testConciseAlignmentStringShuffledInput() {
		// a chain, a branch onto it, a cycle and a self-loop, with keys above
		// the Integer cache range
		int[][] edges = {
				{10, 11}, {11, 12}, {12, 13}, {20, 12},
				{300, 301}, {301, 302}, {302, 300},
				{500, 500},
		};
		List<int[]> edgeList = new ArrayList<>(Arrays.asList(edges));

		String expected = null;
		Random random = new Random(907);
		for (int trial = 0; trial < 20; trial++) {
			Collections.shuffle(edgeList, random);
			Map<Integer, Integer> alignment = new LinkedHashMap<>();
			for (int[] e : edgeList) {
				// new Integer objects, so equal keys are not the same reference
				alignment.put(Integer.valueOf(e[0]), Integer.valueOf(e[1]));
			}
			String str = AlignmentTools.toConciseAlignmentString(alignment);
			if (expected == null) {
				expected = str;
			}
			assertEquals(expected, str, "output depends on input order");
			assertEquals(alignment, AlignmentTools.fromConciseAlignmentString(str));
		}
		assertEquals("10>11>12>13 20>12 300>301>302>300 500>500", expected);
	}
}
