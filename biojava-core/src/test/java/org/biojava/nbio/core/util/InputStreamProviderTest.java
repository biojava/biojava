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
package org.biojava.nbio.core.util;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.lang.management.ManagementFactory;
import java.lang.management.OperatingSystemMXBean;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class InputStreamProviderTest {

	private static File writeZip(Path dir, String name, String content) throws IOException {
		File zip = dir.resolve(name).toFile();
		try (OutputStream os = Files.newOutputStream(zip.toPath());
				ZipOutputStream zos = new ZipOutputStream(os)) {
			if (content != null) {
				zos.putNextEntry(new ZipEntry("entry.txt"));
				zos.write(content.getBytes(StandardCharsets.UTF_8));
				zos.closeEntry();
			}
		}
		return zip;
	}

	private static String readAll(InputStream in) throws IOException {
		try (InputStream is = in) {
			return new String(is.readAllBytes(), StandardCharsets.UTF_8);
		}
	}

	@Test
	void readsFirstZipEntry(@TempDir Path tmp) throws IOException {
		File zip = writeZip(tmp, "one.zip", "hello");
		assertEquals("hello", readAll(new InputStreamProvider().getInputStream(zip)));
	}

	@Test
	void emptyZipThrows(@TempDir Path tmp) throws IOException {
		File zip = writeZip(tmp, "empty.zip", null);
		assertThrows(IOException.class, () -> new InputStreamProvider().getInputStream(zip));
	}

	@Test
	void closingZipStreamReleasesTheFile(@TempDir Path tmp) throws IOException {
		OperatingSystemMXBean os = ManagementFactory.getOperatingSystemMXBean();
		assumeTrue(os instanceof com.sun.management.UnixOperatingSystemMXBean,
				"needs an open file descriptor count");
		com.sun.management.UnixOperatingSystemMXBean unix = (com.sun.management.UnixOperatingSystemMXBean) os;

		// distinct files: the JDK shares one descriptor among ZipFiles opened on the same file
		int opens = 50;
		File[] zips = new File[opens];
		for (int i = 0; i < opens; i++) {
			zips[i] = writeZip(tmp, "z" + i + ".zip", "hello");
		}
		InputStreamProvider provider = new InputStreamProvider();
		readAll(provider.getInputStream(writeZip(tmp, "warmup.zip", "hello"))); // warm up class loading
		long before = unix.getOpenFileDescriptorCount();
		for (File zip : zips) {
			readAll(provider.getInputStream(zip));
		}
		long grown = unix.getOpenFileDescriptorCount() - before;
		assertTrue(grown < opens / 2, "open file descriptors grew by " + grown + " over " + opens + " opens");
	}
}
