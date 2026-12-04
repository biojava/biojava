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
package org.biojava.nbio.core.sequence.loader;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;

import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import org.biojava.nbio.core.sequence.ProteinSequence;
import org.biojava.nbio.core.sequence.compound.AminoAcidCompound;
import org.biojava.nbio.core.sequence.compound.AminoAcidCompoundSet;
import org.biojava.nbio.core.sequence.features.AbstractFeature;
import org.biojava.nbio.core.sequence.template.AbstractSequence;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Builds proteins whose GenBank records have a {@code coded_by} qualifier, which makes
 * {@link ProteinSequence} fetch the parent nucleotide sequence from NCBI efetch.
 * <p>
 * The protein records are read from local copies; only the parent fetch hits NCBI. This lives
 * in the integration tests because NCBI rate-limits (HTTP 429) unauthenticated clients, which
 * made it flaky in the parallel PR builds; here a failed fetch is retried after a pause. Moved from GenbankProxySequenceReaderTest in
 * biojava-core.
 *
 * @author Jacek Grzebyta
 * @author Paolo Pavan
 */
class GenbankProxyParentSequenceTest {

	/** Pauses before rebuilding a protein whose parent fetch failed. */
	private static final long[] RETRY_PAUSES_MILLIS = {2_000, 5_000, 10_000};

	@TempDir
	Path cacheDir;

	@ParameterizedTest
	@ValueSource(strings = {"399235158", "7525057", "379015144", "152970917"})
	void parentSequenceIsFetched(String gi) throws Exception {
		try (InputStream in = getClass().getResourceAsStream("/org/biojava/nbio/core/sequence/loader/" + gi + ".gb")) {
			Files.copy(in, cacheDir.resolve(gi + ".gb"));
		}
		GenbankProxySequenceReader<AminoAcidCompound> reader = new GenbankProxySequenceReader<>(
				cacheDir.toString(), gi, AminoAcidCompoundSet.getAminoAcidCompoundSet());

		ProteinSequence seq = buildWithRetries(reader);

		List<AbstractFeature<AbstractSequence<AminoAcidCompound>, AminoAcidCompound>> cdss = reader.getFeatures().get("CDS");
		assertNotNull(cdss);
		assertEquals(1, cdss.size());
		assertNotNull(cdss.get(0).getQualifiers().get("coded_by").get(0));

		AbstractSequence<?> parentSeq = seq.getParentSequence();
		assertNotNull(parentSeq, "parent sequence not fetched from NCBI, see the log for the error");
		assertFalse(parentSeq.getSequenceAsString().isEmpty());

		// NCBI allows 3 requests/s without an API key, see https://github.com/biojava/biojava/issues/837
		Thread.sleep(500);
	}

	/**
	 * Builds the protein, which fetches its parent from NCBI, building it again after a pause
	 * while the parent is missing. A failed fetch (e.g. HTTP 429, often caused by other traffic
	 * from the same CI runner IP) leaves the parent null; it is logged by ProteinSequence.
	 */
	private static ProteinSequence buildWithRetries(GenbankProxySequenceReader<AminoAcidCompound> reader)
			throws InterruptedException {
		ProteinSequence seq = new ProteinSequence(reader);
		for (int retry = 0; retry < RETRY_PAUSES_MILLIS.length && seq.getParentSequence() == null; retry++) {
			Thread.sleep(RETRY_PAUSES_MILLIS[retry]);
			seq = new ProteinSequence(reader);
		}
		return seq;
	}
}
