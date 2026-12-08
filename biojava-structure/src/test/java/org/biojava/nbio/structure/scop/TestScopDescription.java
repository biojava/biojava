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
package org.biojava.nbio.structure.scop;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;

import org.junit.jupiter.api.Test;

class TestScopDescription {

	private static ScopDescription withId(String id) {
		ScopDescription d = new ScopDescription();
		d.setClassificationId(id);
		return d;
	}

	@Test
	void classificationIdPrefixes() {
		ScopDescription d = withId("b.5.1.1");
		assertEquals("b", d.getClassificationId(ScopCategory.Class));
		assertEquals("b.5", d.getClassificationId(ScopCategory.Fold));
		assertEquals("b.5.1", d.getClassificationId(ScopCategory.Superfamily));
		assertEquals("b.5.1.1", d.getClassificationId(ScopCategory.Family));
	}

	@Test
	void unsupportedCategoryThrows() {
		ScopDescription d = withId("b.5.1.1");
		assertThrows(IllegalArgumentException.class, () -> d.getClassificationId(ScopCategory.Domain));
	}

	@Test
	void missingIdGivesNull() {
		assertNull(withId(null).getClassificationId(ScopCategory.Class));
	}
}
