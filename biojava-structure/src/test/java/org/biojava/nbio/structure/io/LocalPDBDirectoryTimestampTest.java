package org.biojava.nbio.structure.io;

import com.sun.net.httpserver.HttpServer;
import org.junit.Test;

import java.net.InetSocketAddress;
import java.net.URL;
import java.time.Instant;
import java.util.Arrays;
import java.util.Date;
import java.util.List;
import java.util.concurrent.CopyOnWriteArrayList;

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

	@Test
	public void resolvesRelativeRedirectAgainstEffectiveUrl() throws Exception {
		List<String> paths = new CopyOnWriteArrayList<>();
		HttpServer server = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
		server.createContext("/", exchange -> {
			String path = exchange.getRequestURI().getPath();
			paths.add(path);
			try {
				switch (path) {
				case "/start":
					exchange.getResponseHeaders().add("Location", "/dir/moved");
					exchange.sendResponseHeaders(302, -1);
					break;
				case "/dir/moved":
					exchange.getResponseHeaders().add("Location", "file");
					exchange.sendResponseHeaders(308, -1);
					break;
				case "/dir/file":
				case "/file":
					exchange.getResponseHeaders().add("Last-Modified", path.equals("/dir/file")
							? "Sat, 01 Jan 2022 00:00:00 GMT" : "Fri, 01 Jan 2021 00:00:00 GMT");
					exchange.sendResponseHeaders(200, -1);
					break;
				default:
					exchange.sendResponseHeaders(404, -1);
				}
			} finally {
				exchange.close();
			}
		});
		server.start();
		try {
			URL root = new URL("http://127.0.0.1:" + server.getAddress().getPort());
			Date expected = Date.from(Instant.parse("2022-01-01T00:00:00Z"));
			Date direct = LocalPDBDirectory.getLastModifiedTime(new URL(root, "/dir/moved"));
			assertEquals(Arrays.asList("/dir/moved", "/dir/file"), paths);
			assertEquals(expected, direct);

			paths.clear();
			Date mixed = LocalPDBDirectory.getLastModifiedTime(new URL(root, "/start"));
			assertEquals("Timestamp was " + mixed, Arrays.asList("/start", "/dir/moved", "/dir/file"), paths);
			assertEquals(expected, mixed);
		} finally {
			server.stop(0);
		}
	}
}
