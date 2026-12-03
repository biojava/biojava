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
package org.biojava.nbio.alignment.io;

//import java.io.BufferedReader;
//import java.io.IOException;

import org.biojava.nbio.core.sequence.template.AbstractSequence;
import org.junit.Assert;
import org.junit.Test;

import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.zip.GZIPInputStream;

//import java.io.InputStreamReader;

public class TestStockholmParser {

//	public void testStockholmParser(){
//
//		InputStream inStream = this.getClass().getResourceAsStream("/test.sth");
//
//		StockholmFileParser fileParser = new StockholmFileParser();
//
//		BufferedReader buf;
//		if (inStream == null) {
//			fail("input stream is null!");
//		}
//
//		buf = new BufferedReader(new InputStreamReader(inStream));
//
//		try {
//			StockholmStructure data = fileParser.parseFile(buf);
//			System.out.println(data);
//
//			assertTrue(data.getBioSequences().size()==5);
//
//			AbstractSequence<?> seq = data.getBioSequences().get(0);
//			assertTrue(seq != null );
//
//			assertEquals(seq.getSequenceAsString(),"MTCRAQLIAVPRASSLAEAIACAQKMRVSRVPVYERS");
//
//		} catch (Exception e) {
//
//			e.printStackTrace();
//			fail(e.getMessage());
//		}
//
//
//	}

	@Test
	public void testStockholmProfiles() throws Exception {
		String input = "# STOCKHOLM 1.0\nfirst/1-2 a-.C\nsecond -Gu.\n//\n";
		StockholmStructure structure = new StockholmFileParser().parse(
				new ByteArrayInputStream(input.getBytes(StandardCharsets.US_ASCII)));

		Assert.assertEquals(4, structure.getProteinProfile().getLength());
		var rna = structure.getRNAProfile();
		Assert.assertEquals(2, rna.getSize());
		Assert.assertEquals(4, rna.getLength());
		Assert.assertEquals("first/1-2", rna.getAlignedSequence(1).getOriginalSequence().getAccession().getID());
		Assert.assertEquals(Integer.valueOf(2), rna.getAlignedSequence(1).getOriginalSequence().getBioEnd());
		for (var row : rna) {
			if ("first/1-2".equals(row.getOriginalSequence().getAccession().getID())) {
				Assert.assertEquals("AC", row.getOriginalSequence().getSequenceAsString());
				Assert.assertEquals("A--C", row.getSequenceAsString());
			} else {
				Assert.assertEquals("second", row.getOriginalSequence().getAccession().getID());
				Assert.assertEquals("GU", row.getOriginalSequence().getSequenceAsString());
				Assert.assertEquals("-GU-", row.getSequenceAsString());
			}
		}
	}

	@Test(expected = IllegalArgumentException.class)
	public void testAllGapProfileRow() throws Exception {
		StockholmStructure structure = new StockholmStructure();
		structure.appendToSequence("first", ".-");
		structure.getRNAProfile();
	}

	@Test(expected = IllegalArgumentException.class)
	public void testUnequalProfileRows() throws Exception {
		StockholmStructure structure = new StockholmStructure();
		structure.appendToSequence("first", "AC");
		structure.appendToSequence("second", "AC-");
		structure.getProteinProfile();
	}

	@Test
	public void testPiwi(){
		try {
			InputStream inStream = new GZIPInputStream(this.getClass().getResourceAsStream("/piwi.sth.gz"));

			Assert.assertNotNull(inStream);

			StockholmFileParser fileParser = new StockholmFileParser();

			StockholmStructure data = fileParser.parse(inStream);

			Assert.assertTrue("Did not get enough sequences!", data.getBioSequences(false).size() == 20);

			AbstractSequence<?> seq = data.getBioSequences(false).get(0);
			Assert.assertTrue(seq != null);

			Assert.assertTrue(seq.getSequenceAsString().length() > 20);

		} catch (Exception e) {

			e.printStackTrace();
			Assert.fail(e.getMessage());
		}


	}

}
