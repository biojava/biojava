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
package org.biojava.nbio.core.sequence;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;

import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;

import org.biojava.nbio.core.sequence.compound.AminoAcidCompound;
import org.biojava.nbio.core.sequence.compound.AminoAcidCompoundSet;
import org.biojava.nbio.core.sequence.loader.GenbankProxySequenceReader;
import org.biojava.nbio.core.sequence.loader.StringProxySequenceReader;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

public class ProteinSequenceTest {

    @Test
    void basicTest() throws Exception {
        ProteinSequence proteinSequence = new ProteinSequence("ARNDCEQGHILKMFPSTWYVBZJX");
        assertNotNull(proteinSequence.toString());
        assertEquals(24, proteinSequence.getLength());

        StringProxySequenceReader<AminoAcidCompound> sequenceStringProxyLoader = new StringProxySequenceReader<AminoAcidCompound>(
                "XRNDCEQGHILKMFPSTWYVBZJA", AminoAcidCompoundSet.getAminoAcidCompoundSet());
        ProteinSequence proteinSequenceFromProxy = new ProteinSequence(sequenceStringProxyLoader);
        assertNotNull(proteinSequenceFromProxy.toString());
        assertEquals(24, proteinSequence.getLength());
    }

    /**
     * A record with a {@code coded_by} qualifier makes the constructor fetch the parent
     * nucleotide sequence from NCBI. When that fetch fails (e.g. HTTP 429), the protein must
     * still be built, just without a parent sequence.
     */
    @Test
    void parentFetchFailureLeavesNoParent(@TempDir Path cacheDir) throws Exception {
        String gi = "379015144"; // coded_by="complement(NC_016912.1:1946987..1948003)"
        try (InputStream in = getClass().getResourceAsStream("/org/biojava/nbio/core/sequence/loader/" + gi + ".gb")) {
            Files.copy(in, cacheDir.resolve(gi + ".gb"));
        }
        GenbankProxySequenceReader<AminoAcidCompound> reader = new GenbankProxySequenceReader<>(
                cacheDir.toString(), gi, AminoAcidCompoundSet.getAminoAcidCompoundSet());

        ProteinSequence seq = new ProteinSequence(reader, AminoAcidCompoundSet.getAminoAcidCompoundSet(),
                accession -> { throw new IOException("Server returned HTTP response code: 429"); });

        assertEquals(338, seq.getLength());
        assertNull(seq.getParentSequence());
    }
}
