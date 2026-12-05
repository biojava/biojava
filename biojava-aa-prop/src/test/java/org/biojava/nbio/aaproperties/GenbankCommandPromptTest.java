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

import static org.biojava.nbio.aaproperties.CommandPromptTest.ALL_PROPERTIES;
import static org.biojava.nbio.aaproperties.CommandPromptTest.assertTable;
import static org.biojava.nbio.aaproperties.CommandPromptTest.runToStandardOutput;
import static org.biojava.nbio.aaproperties.CommandPromptTest.tempOutput;

import java.io.File;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.List;

import org.junit.Test;

public class GenbankCommandPromptTest {

	private static final String INPUT = "./src/test/resources/BondFeature.gb";
	// for GenBank input the sequence name is the whole LOCUS line
	private static final List<String> NAMES = Collections.singletonList(
			"NP_000257                133 aa            linear   PRI 27-MAR-2008");

	@Test
	public void testAdvancedXMLExample() throws Exception{
		File output = tempOutput(".csv");
		CommandPrompt.run(new String[] {"-i", INPUT,
				"-x", "./src/main/resources/AdvancedAminoAcidComposition.xml",
				"-0", "0", "-0", "1", "-a", "-o", output.toString()});
		List<String> header = new ArrayList<>(Arrays.asList("SequenceName", "0", "1"));
		header.addAll(ALL_PROPERTIES.subList(1, ALL_PROPERTIES.size()));
		assertTable(Files.readAllLines(output.toPath()), ",", header, NAMES);
	}

	@Test
	public void testExample1() throws Exception{
		File output = tempOutput(".tsv");
		CommandPrompt.run(new String[] {"-i", INPUT, "-a", "-o", output.toString(), "-f", "tsv"});
		assertTable(Files.readAllLines(output.toPath()), "\t", ALL_PROPERTIES, NAMES);
	}

	@Test
	public void testExample1WithCSV() throws Exception{
		File output = tempOutput(".csv");
		CommandPrompt.run(new String[] {"-i", INPUT, "-a", "-o", output.toString(), "-f", "csv"});
		assertTable(Files.readAllLines(output.toPath()), ",", ALL_PROPERTIES, NAMES);
	}

	@Test
	public void testExample2() throws Exception{
		List<String> lines = runToStandardOutput("-i", INPUT, "-1", "-3", "-7");
		assertTable(lines, ",", Arrays.asList("SequenceName", "MolecularWeight",
				"ExtinctionCoefficient_True", "ExtinctionCoefficient_False", "IsoelectricPoint"), NAMES);
	}

	@Test
	public void testExample3() throws Exception{
		List<String> lines = runToStandardOutput("-i", INPUT, "-0", "A", "-0", "N", "-1");
		assertTable(lines, ",", Arrays.asList("SequenceName", "A", "N", "MolecularWeight"), NAMES);
	}
}
