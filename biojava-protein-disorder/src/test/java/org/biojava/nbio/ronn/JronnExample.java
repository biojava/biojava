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
package org.biojava.nbio.ronn;

import org.biojava.nbio.data.sequence.FastaSequence;
import org.biojava.nbio.data.sequence.SequenceUtil;
import org.biojava.nbio.ronn.Jronn.Range;
import org.junit.Test;

import java.io.FileInputStream;
import java.io.IOException;
import java.util.List;
import java.util.Map;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;


public class JronnExample {

	/*
	@Test
	public void highPerformanceDisorderCalculation() {
		try {
			Jronn.calculateDisorder("src/test/resources/fasta.in", "src/test/resources/result.txt", 4, ResultLayout.HORIZONTAL);
		} catch (FileNotFoundException e) {
			e.printStackTrace();
			fail(e.getMessage());
		} catch (IOException e) {
			e.printStackTrace();
			fail(e.getMessage());
		}
	}
	*/

	private static final FastaSequence SINGLE = new FastaSequence("name", "LLRGRHLMNGTMIMRPWNFLNDHHFPKFFPHLIEQQAIWLADWWRKKHC" +
				"RPLPTRAPTMDQWDHFALIQKHWTANLWFLTFPFNDKWGWIWFLKDWTPGSADQAQRACTWFFCHGHDTN" +
				"CQIIFEGRNAPERADPMWTGGLNKHIIARGHFFQSNKFHFLERKFCEMAEIERPNFTCRTLDCQKFPWDDP");

	private static void assertScores(FastaSequence sequence, float[] scores) {
		assertEquals(sequence.getLength(), scores.length);
		for (float score : scores) {
			assertTrue("score " + score + " should be a probability", score >= 0 && score <= 1);
		}
	}

	private static void assertRanges(FastaSequence sequence, Range[] ranges) {
		int previousTo = 0;
		for (Range range : ranges) {
			assertTrue("range " + range + " should start after the previous one", range.from > previousTo);
			assertTrue("range " + range + " should not be empty", range.from <= range.to);
			assertTrue("range " + range + " should lie on the sequence", range.to <= sequence.getLength());
			previousTo = range.to;
		}
	}

	@Test
	public void rawScoresForMultipleSequences() throws IOException {
		final List<FastaSequence> sequences = SequenceUtil.readFasta(new FileInputStream("src/test/resources/fasta.in"));
		Map<FastaSequence, float[]> rawProbabilityScores = Jronn.getDisorderScores(sequences);
		assertEquals(sequences.size(), rawProbabilityScores.size());
		for (FastaSequence sequence : sequences) {
			assertScores(sequence, rawProbabilityScores.get(sequence));
		}
	}

	@Test
	public void rawScoresForSingleSequence() {
		assertScores(SINGLE, Jronn.getDisorderScores(SINGLE));
	}

	@Test
	public void disorderForMultipleSequences() throws IOException {
		final List<FastaSequence> sequences = SequenceUtil.readFasta(new FileInputStream("src/test/resources/fasta.in"));
		Map<FastaSequence, Range[]> ranges = Jronn.getDisorder(sequences);
		assertEquals(sequences.size(), ranges.size());
		for (FastaSequence sequence : sequences) {
			assertRanges(sequence, ranges.get(sequence));
		}
	}

	@Test
	public void disorderForSingleSequence() {
		Range[] ranges = Jronn.getDisorder(SINGLE);
		assertTrue("this sequence has disordered regions", ranges.length > 0);
		assertRanges(SINGLE, ranges);
	}
}
