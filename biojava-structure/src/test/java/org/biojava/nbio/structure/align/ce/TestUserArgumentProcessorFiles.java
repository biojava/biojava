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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;

import java.io.File;
import java.net.URL;

import org.biojava.nbio.structure.Atom;
import org.biojava.nbio.structure.Structure;
import org.biojava.nbio.structure.StructureTools;
import org.biojava.nbio.structure.align.model.AFPChain;
import org.junit.jupiter.api.Test;

/**
 * The command-line -file1/-file2 options must read mmCIF as well as PDB files
 * (issue #443).
 */
public class TestUserArgumentProcessorFiles {

	private static String resourcePath(String name) throws Exception {
		URL url = TestUserArgumentProcessorFiles.class.getResource("/" + name);
		assertNotNull(url, "missing test resource " + name);
		return new File(url.toURI()).getAbsolutePath();
	}

	@Test
	public void testAlignPdbAndCifFiles() throws Exception {
		CeUserArgumentProcessor processor = new CeUserArgumentProcessor();

		String pdbFile = resourcePath("4hhb.pdb.gz");
		String cifFile = resourcePath("4hhb.cif.gz");

		Structure s1 = processor.getStructure(null, null, pdbFile);
		Structure s2 = processor.getStructure(null, null, cifFile);
		assertNotNull(s1, "PDB file could not be read");
		assertNotNull(s2, "mmCIF file could not be read");

		Atom[] ca1 = StructureTools.getRepresentativeAtomArray(s1);
		Atom[] ca2 = StructureTools.getRepresentativeAtomArray(s2);
		assertEquals(ca1.length, ca2.length);

		AFPChain afpChain = processor.getAlgorithm().align(ca1, ca2, processor.getParameters());
		assertEquals(ca1.length, afpChain.getOptLength());
	}

	@Test
	public void testCifFileFromUrl() throws Exception {
		CeUserArgumentProcessor processor = new CeUserArgumentProcessor();
		String cifUrl = new File(resourcePath("4hhb.cif.gz")).toURI().toURL().toString();

		Structure s = processor.getStructure(null, null, cifUrl);
		assertNotNull(s, "mmCIF URL could not be read");
		assertEquals(4, s.getPolyChains().size());
	}
}
