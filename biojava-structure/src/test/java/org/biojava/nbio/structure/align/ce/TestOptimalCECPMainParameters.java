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
package org.biojava.nbio.structure.align.ce;

import static org.junit.jupiter.api.Assertions.assertSame;

import org.biojava.nbio.structure.Atom;
import org.biojava.nbio.structure.align.model.AFPChain;
import org.junit.jupiter.api.Test;

/**
 * Checks that the parameters given to {@link OptimalCECPMain#setParameters}
 * are the ones used by the alignment.
 */
class TestOptimalCECPMainParameters {

	/** Records the parameters passed down instead of aligning. */
	private static class RecordingOptimalCECPMain extends OptimalCECPMain {
		Object seen;

		@Override
		public AFPChain alignPermuted(Atom[] ca1, Atom[] ca2, Object param, int cp) {
			seen = param;
			return null;
		}
	}

	@Test
	void twoArgAlignUsesParametersSetBySetParameters() throws Exception {
		OptimalCECPParameters params = new OptimalCECPParameters();
		params.setTryAllCPs(false);
		params.setCPPoint(0);
		params.setWinSize(12);

		RecordingOptimalCECPMain aligner = new RecordingOptimalCECPMain();
		aligner.setParameters(params);
		aligner.align(new Atom[0], new Atom[0]);

		assertSame(params, aligner.seen);
	}
}
