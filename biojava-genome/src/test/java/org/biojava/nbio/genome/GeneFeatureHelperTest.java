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
package org.biojava.nbio.genome;

import org.biojava.nbio.genome.parsers.gff.FeatureList;
import org.biojava.nbio.genome.parsers.gff.GFF3Reader;
import org.biojava.nbio.genome.parsers.gff.GFF3Writer;
import org.biojava.nbio.core.sequence.ChromosomeSequence;
import org.biojava.nbio.core.sequence.GeneSequence;
import org.biojava.nbio.core.sequence.ProteinSequence;
import org.biojava.nbio.core.sequence.io.FastaWriterHelper;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.Assertions;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.File;
import java.io.FileOutputStream;
import java.nio.file.Files;
import java.util.Collection;
import java.util.LinkedHashMap;
import java.util.Map;

/**
 *
 * @author Scooter Willis 
 */
class GeneFeatureHelperTest {

	private static final Logger logger = LoggerFactory.getLogger(GeneFeatureHelperTest.class);

	@BeforeEach
	public void setUp() throws Exception {
	}

	@AfterEach
	public void tearDown() throws Exception {
	}

	@Test
    void testZeroLocation() throws Exception {

		FeatureList listGenes = GFF3Reader.read("src/test/resources/amphimedon.gff3");
		Assertions.assertEquals(2, listGenes.size());
	}

	/**
	 * Test of loadFastaAddGeneFeaturesFromUpperCaseExonFastaFile method, of class GeneFeatureHelper.
	 *
	 * @throws Exception
	 */

	@Test
    void testLoadFastaAddGeneFeaturesFromUpperCaseExonFastaFile() throws Exception {
		// logger.info("loadFastaAddGeneFeaturesFromUpperCaseExonFastaFile");
		File fastaSequenceFile = new File("src/test/resources/volvox_all.fna");
		File uppercaseFastaFile = new File("src/test/resources/volvox_all_genes_exon_uppercase.fna");
		boolean throwExceptionGeneNotFound = false;
		LinkedHashMap<String, ChromosomeSequence> chromosomeSequenceHashMap = GeneFeatureHelper
				.loadFastaAddGeneFeaturesFromUpperCaseExonFastaFile(fastaSequenceFile, uppercaseFastaFile,
						throwExceptionGeneNotFound);

		File tmp = Files.createTempFile("volvox_all_genes_exon_uppercase","gff3").toFile();
		tmp.deleteOnExit();
		FileOutputStream fo = new FileOutputStream(tmp);
		GFF3Writer gff3Writer = new GFF3Writer();
		gff3Writer.write(fo, chromosomeSequenceHashMap);
		fo.close();

		ChromosomeSequence ctgA = chromosomeSequenceHashMap.get("ctgA");
		Assertions.assertNotNull(ctgA);
		Assertions.assertNotNull(ctgA.getGene("EDEN"), "EDEN gene should be added from the upper case exon file");
		Assertions.assertTrue(Files.readAllLines(tmp.toPath()).stream().anyMatch(l -> l.contains("EDEN")),
				"written GFF3 should contain the EDEN gene");

	}

	/**
	 * Test of outputFastaSequenceLengthGFF3 method, of class GeneFeatureHelper.
	 */
	@Test
    void testOutputFastaSequenceLengthGFF3() throws Exception {
		// logger.info("outputFastaSequenceLengthGFF3");

		File fastaSequenceFile = new File("src/test/resources/volvox_all.fna");
		File gffFile = Files.createTempFile("volvox_length","gff3").toFile();
		gffFile.deleteOnExit();
		GeneFeatureHelper.outputFastaSequenceLengthGFF3(fastaSequenceFile, gffFile);
		Assertions.assertEquals(
				Files.readAllLines(new File("src/test/resources/volvox_length_reference.gff3").toPath()),
				Files.readAllLines(gffFile.toPath()),
				"volvox_length.gff3 and volvox_length_output.gff3 are not equal");

	}

	/**
	 * Test if the note from a gff3 file is added to the gene sequence
	 *
	 * @throws Exception
	 */

	@Test
    void testAddGFF3Note() throws Exception {
		Map<String, ChromosomeSequence> chromosomeSequenceList = GeneFeatureHelper
				.loadFastaAddGeneFeaturesFromGmodGFF3(new File("src/test/resources/volvox_all.fna"), new File(
						"src/test/resources/volvox.gff3"), false);
		ChromosomeSequence ctgASequence = chromosomeSequenceList.get("ctgA");
		GeneSequence edenGeneSequence = ctgASequence.getGene("EDEN");
		Assertions.assertTrue(edenGeneSequence.getNotesList().contains("protein kinase"),
				"EDEN notes: " + edenGeneSequence.getNotesList());
	}

	/**
	 * Test of getProteinSequences method, of class GeneFeatureHelper. Used gff3 file that was modified from the volvox
	 * gff version. Do not have the reference protein that is generated from each CDS record so subject to being
	 * incorrect without a validated test case. Could not find anyone providing a gff3 test case with expected protein
	 * output.
	 */
	@Test
    void testGetProteinSequences() throws Exception {
		Map<String, ChromosomeSequence> chromosomeSequenceList = GeneFeatureHelper
				.loadFastaAddGeneFeaturesFromGmodGFF3(new File("src/test/resources/volvox_all.fna"), new File(
						"src/test/resources/volvox.gff3"), false);
		Map<String, ProteinSequence> proteinSequenceList = GeneFeatureHelper
				.getProteinSequences(chromosomeSequenceList.values());
		// for(ProteinSequence proteinSequence : proteinSequenceList.values()){
		// logger.info("Output={}", proteinSequence.getSequenceAsString());
		// }
		File tmp = Files.createTempFile("volvox_all","faa").toFile();
		tmp.deleteOnExit();
		FastaWriterHelper.writeProteinSequence(tmp, proteinSequenceList.values());
		Assertions.assertEquals(
				Files.readAllLines(new File("src/test/resources/volvox_all_reference.faa").toPath()),
				Files.readAllLines(tmp.toPath()),
				"volvox_all_reference.faa and volvox_all.faa are not equal");
	}

	/**
	 * Test of getGeneSequences method, of class GeneFeatureHelper.
	 */
	@Test
    void testGetGeneSequences() throws Exception {
		// logger.info("getGeneSequences");
		Map<String, ChromosomeSequence> chromosomeSequenceList = GeneFeatureHelper
				.loadFastaAddGeneFeaturesFromGmodGFF3(new File("src/test/resources/volvox_all.fna"), new File(
						"src/test/resources/volvox.gff3"), true);
		Map<String, GeneSequence> geneSequenceHashMap = GeneFeatureHelper
				.getGeneSequences(chromosomeSequenceList.values());
		Collection<GeneSequence> geneSequences = geneSequenceHashMap.values();

		File tmp = Files.createTempFile("volvox_all_genes_exon_uppercase","fna").toFile();
		tmp.deleteOnExit();
		FastaWriterHelper.writeGeneSequence(tmp, geneSequences, true);

		Assertions.assertFalse(geneSequences.isEmpty());
		long headers = Files.readAllLines(tmp.toPath()).stream().filter(l -> l.startsWith(">")).count();
		Assertions.assertEquals(geneSequences.size(), headers);
	}

}
