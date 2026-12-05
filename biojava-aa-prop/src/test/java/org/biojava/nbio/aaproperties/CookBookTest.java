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
package org.biojava.nbio.aaproperties;

import static org.junit.Assert.assertEquals;

import java.io.File;
import java.util.Map;

import org.biojava.nbio.aaproperties.xml.AminoAcidCompositionTable;
import org.junit.Test;

/**
 * The examples from the BioJava cookbook, with their expected results.
 */
public class CookBookTest {

	private static final String SEQUENCE = "QIKDLLVSSSTDLDTTLVLVNAIYFKGMWKTAFNAEDTREMPFHVTKQESKPVQMMCMNNSFNVATLPAE";
	private static final File AMINO_ACID_COMPOSITION = new File("./src/main/resources/AminoAcidComposition.xml");

	@Test
	public void shortExample1(){
		assertEquals(7928.13, PeptideProperties.getMolecularWeight(SEQUENCE), 0.01);
	}

	@Test
	public void shortExample2() throws Exception{
		// element masses from the XML give a slightly different weight than the built-in residue masses
		assertEquals(7928.06, PeptideProperties.getMolecularWeight(SEQUENCE, AMINO_ACID_COMPOSITION), 0.01);
	}

	@Test
	public void shortExample3() throws Exception{
		String[] sequences = new String[3];
		sequences[0] = SEQUENCE;
		sequences[1] = "KMKILELPFASGDLSMLVLLPDEVSDLERIEKTINFEKLTEWTNPNTMEKRRVKVYLPQMKIEEKYNLTS";
		sequences[2] = "VLMALGMTDLFIPSANLTGISSAESLKISQAVHGAFMELSEDGIEMAGSTGVIEDIKHSPESEQFRADHP";
		double[] expected = {7928.06, 8286.62, 7416.27};

		AminoAcidCompositionTable table = PeptideProperties.obtainAminoAcidCompositionTable(AMINO_ACID_COMPOSITION);

		for (int i = 0; i < sequences.length; i++) {
			assertEquals(expected[i], PeptideProperties.getMolecularWeightBasedOnXML(sequences[i], table), 0.01);
		}
	}

	@Test
	public void shortExample4(){
		//Enrichment of a specific amino acid type: 5 alanines in 70 residues
		assertEquals(5.0 / 70, PeptideProperties.getEnrichment(SEQUENCE, "A"), 1e-9);

		//Enrichment of a list of amino acid types
		Map<String, Double> composition = PeptideProperties.getAACompositionString(SEQUENCE);
		assertEquals(0.0, composition.get("X"), 1e-9);
		assertEquals(5.0 / 70, composition.get("A"), 1e-9);
		assertEquals(1.0, composition.values().stream().mapToDouble(Double::doubleValue).sum(), 1e-9);
	}

	@Test
	public void shortExample5(){
		// one W, one Y and two C (one cystine)
		String sequence = "QIKDLLVSSSTDLDTTLVLVNAIYFKGMWKTAFNAEDTRECMPFHVTKQESKPVQMMCMNNSFNVATLPAE";

		//Extinction Coefficient: 5500 (W) + 1490 (Y), plus 125 per cystine when Cys are not reduced
		assertEquals(6990.0, PeptideProperties.getExtinctionCoefficient(sequence, true), 1e-9);
		assertEquals(7115.0, PeptideProperties.getExtinctionCoefficient(sequence, false), 1e-9);

		//Absorbance: extinction coefficient divided by molecular weight
		double mw = PeptideProperties.getMolecularWeight(sequence);
		assertEquals(6990.0 / mw, PeptideProperties.getAbsorbance(sequence, true), 1e-9);
		assertEquals(7115.0 / mw, PeptideProperties.getAbsorbance(sequence, false), 1e-9);

		assertEquals(47.7634, PeptideProperties.getInstabilityIndex(sequence), 1e-4);
		assertEquals(75.4930, PeptideProperties.getApliphaticIndex(sequence), 1e-4);
		assertEquals(-0.1099, PeptideProperties.getAvgHydropathy(sequence), 1e-4);
		assertEquals(5.09, PeptideProperties.getIsoelectricPoint(sequence), 0.01);
		assertEquals(-2.16, PeptideProperties.getNetCharge(sequence), 0.01);
	}
}
