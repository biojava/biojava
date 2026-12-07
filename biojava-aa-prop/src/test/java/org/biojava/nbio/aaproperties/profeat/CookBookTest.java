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
package org.biojava.nbio.aaproperties.profeat;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Map;

import org.biojava.nbio.aaproperties.profeat.IProfeatProperties.ATTRIBUTE;
import org.biojava.nbio.aaproperties.profeat.IProfeatProperties.DISTRIBUTION;
import org.biojava.nbio.aaproperties.profeat.IProfeatProperties.GROUPING;
import org.biojava.nbio.aaproperties.profeat.IProfeatProperties.TRANSITION;
import org.junit.Test;

/**
 * The PROFEAT examples from the BioJava cookbook, with checks on their results.
 */
public class CookBookTest {

	private static final String SEQUENCE = "QIKDLLVSSSTDLDTTLVLVNAIYFKGMWKTAFNAEDTREMPFHVTKQESKPVQMMCMNNSFNVATLPAE";
	private static final double DELTA = 1e-9;

	@Test
	public void shortExample1() throws Exception{
		/*
		 * Composition
		 */
		Map<ATTRIBUTE, Map<GROUPING, Double>> attribute2Grouping2Double = ProfeatProperties.getComposition(SEQUENCE);
		assertEquals(ATTRIBUTE.values().length, attribute2Grouping2Double.size());
		for(ATTRIBUTE a:attribute2Grouping2Double.keySet()){
			Map<GROUPING, Double> g = attribute2Grouping2Double.get(a);
			assertEquals(a.toString(), 1.0, g.get(GROUPING.GROUP1) + g.get(GROUPING.GROUP2) + g.get(GROUPING.GROUP3), DELTA);
		}
		// charge: 6 positive (4 K, 1 R, 1 H), 8 negative (4 D, 4 E), the rest neutral, out of 70
		Map<GROUPING, Double> charge = attribute2Grouping2Double.get(ATTRIBUTE.CHARGE);
		assertEquals(6.0 / 70, charge.get(GROUPING.GROUP1), DELTA);
		assertEquals(56.0 / 70, charge.get(GROUPING.GROUP2), DELTA);
		assertEquals(8.0 / 70, charge.get(GROUPING.GROUP3), DELTA);
	}

	@Test
	public void shortExample2() throws Exception{
		/*
		 * Transition
		 */
		Map<ATTRIBUTE, Map<TRANSITION, Double>> attribute2Transition2Double = ProfeatProperties.getTransition(SEQUENCE);
		assertEquals(ATTRIBUTE.values().length, attribute2Transition2Double.size());
		for(ATTRIBUTE a:attribute2Transition2Double.keySet()){
			// the transitions cover all 69 adjacent pairs
			double sum = attribute2Transition2Double.get(a).values().stream().mapToDouble(Double::doubleValue).sum();
			assertEquals(a.toString(), 1.0, sum, DELTA);
		}
		// no two positively charged residues are adjacent
		assertEquals(0.0, attribute2Transition2Double.get(ATTRIBUTE.CHARGE).get(TRANSITION.BETWEEN_11), DELTA);
	}

	@Test
	public void shortExample3() throws Exception{
		/*
		 * Distribution
		 */
		Map<ATTRIBUTE , Map<GROUPING, Map<DISTRIBUTION, Double>>> attribute2Grouping2Distribution2Double = ProfeatProperties.getDistributionPosition(SEQUENCE);
		assertEquals(ATTRIBUTE.values().length, attribute2Grouping2Distribution2Double.size());
		for(ATTRIBUTE a:attribute2Grouping2Distribution2Double.keySet()){
			for (GROUPING g : GROUPING.values()) {
				Map<DISTRIBUTION, Double> d = attribute2Grouping2Distribution2Double.get(a).get(g);
				String what = a + " " + g + " " + d;
				// positions of the first, 25%, 50%, 75% and last residue of a group can only increase
				assertTrue(what, d.get(DISTRIBUTION.FIRST) <= d.get(DISTRIBUTION.FIRST25));
				assertTrue(what, d.get(DISTRIBUTION.FIRST25) <= d.get(DISTRIBUTION.FIRST50));
				assertTrue(what, d.get(DISTRIBUTION.FIRST50) <= d.get(DISTRIBUTION.FIRST75));
				assertTrue(what, d.get(DISTRIBUTION.FIRST75) <= d.get(DISTRIBUTION.ALL));
				assertTrue(what, d.get(DISTRIBUTION.ALL) <= 1.0);
			}
		}
		// the last negatively charged residue is the final E
		assertEquals(1.0, attribute2Grouping2Distribution2Double.get(ATTRIBUTE.CHARGE).get(GROUPING.GROUP3).get(DISTRIBUTION.ALL), DELTA);
	}
}
