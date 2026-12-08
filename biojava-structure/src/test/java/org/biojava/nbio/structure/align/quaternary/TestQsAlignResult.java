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
package org.biojava.nbio.structure.align.quaternary;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.biojava.nbio.structure.cluster.Subunit;
import org.junit.jupiter.api.Test;

/**
 * Bounds checks of {@link QsAlignResult#setSubunitMap(Map)}. Only the sizes of
 * the subunit lists matter here, so the lists hold nulls.
 */
class TestQsAlignResult {

	private static QsAlignResult resultWithSizes(int n1, int n2) {
		List<Subunit> s1 = Collections.nCopies(n1, null);
		List<Subunit> s2 = Collections.nCopies(n2, null);
		return new QsAlignResult(s1, s2);
	}

	@Test
	void keyEqualToSizeIsOutOfBounds() {
		QsAlignResult result = resultWithSizes(2, 2);
		Map<Integer, Integer> map = new HashMap<>();
		map.put(2, 0); // valid indices of subunits1 are 0 and 1
		assertThrows(IndexOutOfBoundsException.class, () -> result.setSubunitMap(map));
	}

	@Test
	void valueEqualToSizeIsOutOfBounds() {
		QsAlignResult result = resultWithSizes(2, 2);
		Map<Integer, Integer> map = new HashMap<>();
		map.put(0, 2); // valid indices of subunits2 are 0 and 1
		assertThrows(IndexOutOfBoundsException.class, () -> result.setSubunitMap(map));
	}

	@Test
	void emptyMapMeansDifferent() {
		QsAlignResult result = resultWithSizes(2, 2);
		result.setSubunitMap(new HashMap<>());
		assertEquals(QsRelation.DIFFERENT, result.getRelation());
	}

	@Test
	void fullMapIsEquivalent() {
		QsAlignResult result = resultWithSizes(2, 2);
		Map<Integer, Integer> map = new HashMap<>();
		map.put(0, 1);
		map.put(1, 0);
		result.setSubunitMap(map);
		assertEquals(QsRelation.EQUIVALENT, result.getRelation());
	}
}
