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
package org.biojava.nbio.phylo;

import static org.junit.Assert.assertEquals;

import org.biojava.nbio.core.sequence.AccessionID;
import org.biojava.nbio.core.sequence.MultipleSequenceAlignment;
import org.biojava.nbio.core.sequence.ProteinSequence;
import org.biojava.nbio.core.sequence.compound.AminoAcidCompound;
import org.forester.evoinference.matrix.distance.DistanceMatrix;
import org.junit.Test;

/**
 * Test the evolutionary distances of {@link DistanceMatrixCalculator}.
 */
public class TestDistanceMatrixCalculator {

	@Test
	public void testKimuraAndPoissonDistance() throws Exception {
		// 4 of the 10 positions differ
		ProteinSequence s1 = new ProteinSequence("ACDEFGHIKL");
		s1.setAccession(new AccessionID("s1"));
		ProteinSequence s2 = new ProteinSequence("ACDEFGWWWW");
		s2.setAccession(new AccessionID("s2"));

		MultipleSequenceAlignment<ProteinSequence, AminoAcidCompound> msa =
				new MultipleSequenceAlignment<>();
		msa.addAlignedSequence(s1);
		msa.addAlignedSequence(s2);

		DistanceMatrix kimura = DistanceMatrixCalculator.kimuraDistance(msa);
		assertEquals(-Math.log(1 - 0.4 - 0.2 * 0.4 * 0.4), kimura.getValue(0, 1), 1e-9);

		DistanceMatrix poisson = DistanceMatrixCalculator.poissonDistance(msa);
		assertEquals(-Math.log(1 - 0.4), poisson.getValue(0, 1), 1e-9);
	}
}
