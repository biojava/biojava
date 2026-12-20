package org.biojava.nbio.ws.alignment.qblast;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertThrows;

import java.io.IOException;
import java.io.OutputStream;
import java.net.InetAddress;
import java.net.InetSocketAddress;
import java.nio.charset.StandardCharsets;

import org.junit.Test;

import com.sun.net.httpserver.HttpServer;

public class NCBIQBlastServiceTest {

	private static final String PREFIX = "NCBI QBlast refused this request because: ";

	@Test
	public void errorLineWithoutErrorParagraphIsReported() throws Exception {
		assertEquals(PREFIX + "Message ID#24 Error: Failed to read the Blast query",
				refusalFor("  Message ID#24 Error: Failed to read the Blast query  "));
	}

	@Test
	public void errorParagraphMessageIsExtracted() throws Exception {
		assertEquals(PREFIX + "Invalid query",
				refusalFor("<ul><li><p class=\"error\">Invalid query</p></li></ul>"));
	}

	/** Submits a request to a local server answering with the given line, returns the exception message. */
	private static String refusalFor(String responseLine) throws IOException {
		byte[] body = (responseLine + "\n").getBytes(StandardCharsets.UTF_8);
		HttpServer server = HttpServer.create(new InetSocketAddress(InetAddress.getLoopbackAddress(), 0), 0);
		server.createContext("/", exchange -> {
			exchange.sendResponseHeaders(200, body.length);
			try (OutputStream out = exchange.getResponseBody()) {
				out.write(body);
			}
		});
		server.start();
		try {
			NCBIQBlastService service = new NCBIQBlastService(
					"http://" + server.getAddress().getHostString() + ":" + server.getAddress().getPort() + "/");
			NCBIQBlastAlignmentProperties properties = new NCBIQBlastAlignmentProperties();
			properties.setBlastProgram(BlastProgramEnum.blastp);
			properties.setBlastDatabase("swissprot");
			return assertThrows(Exception.class, () -> service.sendAlignmentRequest("MKV", properties)).getMessage();
		} finally {
			server.stop(0);
		}
	}
}
