package org.biojava.nbio.structure.io;

import com.sun.net.httpserver.HttpServer;
import org.junit.Test;

import java.net.InetSocketAddress;
import java.net.URL;
import java.time.Instant;
import java.util.Date;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNull;

public class LocalPDBDirectoryTimestampTest {

	@Test
	public void readsLastModifiedFromFinalResource() throws Exception {
		HttpServer server = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
		server.createContext("/moved", exchange -> {
			exchange.getResponseHeaders().add("Location", "/file");
			exchange.getResponseHeaders().add("Last-Modified", "Fri, 01 Jan 2021 00:00:00 GMT");
			exchange.sendResponseHeaders(308, -1);
			exchange.close();
		});
		server.createContext("/file", exchange -> {
			exchange.getResponseHeaders().add("Last-Modified", "Sat, 01 Jan 2022 00:00:00 GMT");
			exchange.sendResponseHeaders(200, -1);
			exchange.close();
		});
		server.createContext("/missing", exchange -> {
			exchange.getResponseHeaders().add("Last-Modified", "Fri, 01 Jan 2021 00:00:00 GMT");
			exchange.sendResponseHeaders(404, -1);
			exchange.close();
		});
		server.start();
		try {
			URL root = new URL("http://127.0.0.1:" + server.getAddress().getPort());
			Date expected = Date.from(Instant.parse("2022-01-01T00:00:00Z"));
			assertEquals(expected, LocalPDBDirectory.getLastModifiedTime(new URL(root, "/file")));
			assertEquals(expected, LocalPDBDirectory.getLastModifiedTime(new URL(root, "/moved")));
			assertNull(LocalPDBDirectory.getLastModifiedTime(new URL(root, "/missing")));
		} finally {
			server.stop(0);
		}
	}
}
