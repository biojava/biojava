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
package org.biojava.nbio.core.alignment.matrices;

import static org.junit.jupiter.api.Assertions.assertThrows;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;

import org.junit.jupiter.api.Test;

class AAIndexFileParserTest {

	@Test
	void malformedMatrixHeaderIsIOException() {
		String aaindex = "H TEST000000\n"
				+ "D A test matrix\n"
				+ "M rows = ARND\n"; // missing ", cols = ..."
		AAIndexFileParser parser = new AAIndexFileParser();
		assertThrows(IOException.class,
				() -> parser.parse(new ByteArrayInputStream(aaindex.getBytes(StandardCharsets.UTF_8))));
	}
}
