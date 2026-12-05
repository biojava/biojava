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
import static org.junit.Assert.assertFalse;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.Test;

public class CommandPromptTest {

	static final List<String> ALL_PROPERTIES = Arrays.asList("SequenceName",
			"MolecularWeight", "Absorbance_True", "Absorbance_False",
			"ExtinctionCoefficient_True", "ExtinctionCoefficient_False",
			"InstabilityIndex", "ApliphaticIndex", "AverageHydropathyValue",
			"IsoelectricPoint", "NetCharge_pH_7",
			"A", "R", "N", "D", "C", "E", "Q", "G", "H", "I",
			"L", "K", "M", "F", "P", "S", "T", "W", "Y", "V");

	private static final List<String> TEST_FASTA_NAMES = Arrays.asList("SAOV_0114", "SAOV_0094", "SAA6008_00126");

	/**
	 * Runs {@link CommandPrompt} writing to standard output and returns the lines it printed.
	 * Also checks that standard output is still usable afterwards.
	 */
	static List<String> runToStandardOutput(String... args) throws Exception {
		PrintStream original = System.out;
		ByteArrayOutputStream bytes = new ByteArrayOutputStream();
		PrintStream captured = new PrintStream(bytes, true, "UTF-8");
		System.setOut(captured);
		try {
			CommandPrompt.run(args);
		} finally {
			System.setOut(original);
		}
		captured.print("");
		assertFalse("CommandPrompt must not close standard output", captured.checkError());
		return Arrays.asList(new String(bytes.toByteArray(), StandardCharsets.UTF_8).split("\\R"));
	}

	/**
	 * Checks a delimited table: the expected header, one row per expected sequence name,
	 * and every row with as many fields as the header.
	 */
	static void assertTable(List<String> lines, String delimiter, List<String> expectedHeader, List<String> expectedNames) {
		assertEquals("number of lines (header + one per sequence)", expectedNames.size() + 1, lines.size());
		assertEquals(expectedHeader, Arrays.asList(lines.get(0).split(delimiter, -1)));
		List<String> names = new ArrayList<>();
		for (String row : lines.subList(1, lines.size())) {
			String[] fields = row.split(delimiter, -1);
			assertEquals("fields in row " + row, expectedHeader.size(), fields.length);
			for (int i = 1; i < fields.length; i++) {
				Double.parseDouble(fields[i]); // every value is numeric
			}
			names.add(fields[0]);
		}
		assertEquals(expectedNames, names);
	}

	static File tempOutput(String suffix) throws Exception {
		File output = Files.createTempFile("aaprop", suffix).toFile();
		output.deleteOnExit();
		return output;
	}

	@Test
	public void testAdvancedXMLExample() throws Exception{
		File output = tempOutput(".csv");
		CommandPrompt.run(new String[] {"-i", "./src/test/resources/modifiedTest.fasta",
				"-x", "./src/main/resources/AdvancedAminoAcidComposition.xml",
				"-0", "0", "-0", "1", "-a", "-o", output.toString()});
		List<String> header = new ArrayList<>(Arrays.asList("SequenceName", "0", "1"));
		header.addAll(ALL_PROPERTIES.subList(1, ALL_PROPERTIES.size()));
		assertTable(Files.readAllLines(output.toPath()), ",", header, TEST_FASTA_NAMES);
	}

	@Test
	public void testExample1() throws Exception{
		File output = tempOutput(".tsv");
		CommandPrompt.run(new String[] {"-i", "./src/test/resources/test.fasta", "-a", "-o", output.toString(), "-f", "tsv"});
		assertTable(Files.readAllLines(output.toPath()), "\t", ALL_PROPERTIES, TEST_FASTA_NAMES);
	}

	@Test
	public void testExample1WithCSV() throws Exception{
		File output = tempOutput(".csv");
		CommandPrompt.run(new String[] {"-i", "./src/test/resources/test.fasta", "-a", "-o", output.toString(), "-f", "csv"});
		assertTable(Files.readAllLines(output.toPath()), ",", ALL_PROPERTIES, TEST_FASTA_NAMES);
	}

	@Test
	public void testExample2() throws Exception{
		List<String> lines = runToStandardOutput("-i", "./src/test/resources/test.fasta", "-1", "-3", "-7");
		assertTable(lines, ",", Arrays.asList("SequenceName", "MolecularWeight",
				"ExtinctionCoefficient_True", "ExtinctionCoefficient_False", "IsoelectricPoint"), TEST_FASTA_NAMES);
	}

	@Test
	public void testExample3() throws Exception{
		List<String> lines = runToStandardOutput("-i", "./src/test/resources/test.fasta", "-0", "A", "-0", "N", "-1");
		assertTable(lines, ",", Arrays.asList("SequenceName", "A", "N", "MolecularWeight"), TEST_FASTA_NAMES);
	}

	@Test
	public void testWithCases() throws Exception{
		List<String> lower = runToStandardOutput("-i", "./src/test/resources/testWithCases.fasta", "-0", "A", "-0", "N", "-1");
		assertTable(lower, ",", Arrays.asList("SequenceName", "A", "N", "MolecularWeight"), TEST_FASTA_NAMES);
		// mixed case input gives the same results as the upper case one
		assertEquals(runToStandardOutput("-i", "./src/test/resources/test.fasta", "-0", "A", "-0", "N", "-1"), lower);
	}
}
