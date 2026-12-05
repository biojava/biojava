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
package org.biojava.nbio.core.search.io;

import java.io.File;
import java.io.IOException;
import java.text.ParseException;
import java.util.HashMap;
import java.util.Iterator;
import java.util.List;
import java.util.ServiceLoader;
import java.util.NoSuchElementException;
import java.util.Map;

/**
 * Designed by Paolo Pavan.
 * You may want to find my contacts on Github and LinkedIn for code info
 * or discuss major changes.
 * https://github.com/paolopavan
 *
 * @author Paolo Pavan
 */

public class SearchIO implements Iterable<Result>{
	/**
	 * Which ResultFactory class handles each file extension, loaded once, thread-safely,
	 * on first use. Classes rather than instances: factories keep per-file state, so each
	 * SearchIO needs its own.
	 */
	private static final class FactoryClasses {
		static final Map<String, Class<? extends ResultFactory>> BY_EXTENSION = load();

		private static Map<String, Class<? extends ResultFactory>> load() {
			Map<String, Class<? extends ResultFactory>> map = new HashMap<>();
			for (ResultFactory loadedImpl : ServiceLoader.load(ResultFactory.class)) {
				for (String ext : loadedImpl.getFileExtensions()) {
					map.put(ext, loadedImpl.getClass());
				}
			}
			return map;
		}
	}

	final private ResultFactory factory;
	final private File file;

	/**
	 * this threshold applies in retrieving hsp. Those having e-value below this
	 * will not be loaded.
	 */
	private double evalueThreshold = Double.MAX_VALUE;
	/**
	 * contains one object per query sequence describing search results.
	 * Sometime also referred as Iterations.
	 */
	private List<Result> results;

	private final String NOT_SUPPORTED_FILE_EXCEPTION =
			"This extension is not associated with any parser. You can try to specify a ResultFactory object.";

	/**
	 * Build a SearchIO reader and tries to select the appropriate parser inspecting
	 * file extension.
	 *
	 * @param f
	 */
	public SearchIO (File f)  throws IOException, ParseException{
		factory = guessFactory(f);
		file = f;
		if (file.exists()) readResults();
	}

	/**
	 * Build a SearchIO reader and specify a ResultFactory object to be used
	 * for parsing
	 *
	 * @param f
	 * @param factory
	 *
	 * @throws java.io.IOException for file access related issues
	 * @throws java.text.ParseException for file format related issues
	 */
	public SearchIO (File f, ResultFactory factory) throws IOException, ParseException{
		file = f;
		this.factory = factory;
		if (file.exists()) readResults();
	}
	/**
	 * Build a SearchIO reader, specify a ResultFactory object to be used for parsing
	 * and filter hsp retrieved by a e-value threshold.
	 * This usually increase parsing speed
	 * @param f
	 * @param factory
	 * @param maxEvalue
	 *
	 * @throws java.io.IOException for file access related issues
	 * @throws java.text.ParseException for file format related issues
	 */
	public SearchIO(File f, ResultFactory factory, double maxEvalue) throws IOException, ParseException{
		file = f;
		this.factory = factory;
		this.evalueThreshold = maxEvalue;
		if (file.exists()) readResults();
	}

	/**
	 * This method is declared private because it is the default action of constructor
	 * when file exists
	 *
	 * @throws java.io.IOException for file access related issues
	 * @throws java.text.ParseException for file format related issues
	 */
	private void readResults() throws IOException, ParseException {
		factory.setFile(file);
		results = factory.createObjects(evalueThreshold);
	}

	/**
	 * used to write a search report using the guessed or specified factory
	 *
	 * @throws java.io.IOException for file access related issues
	 * @throws java.text.ParseException for file format related issues
	 */
	public void writeResults() throws IOException, ParseException {
		factory.setFile(file);
		factory.createObjects(evalueThreshold);
	}

	/**
	 * Guess factory class to be used using file extension.
	 * It can be used both for read and for in write.
	 * To be ResultFactory classes automatically available to this subsystem
	 * they must be listed in the file org.biojava.nbio.core.search.io.ResultFactory
	 * located in src/main/resources
	 *
	 * @param f: file. Its last extension (text after last dot) will be compared
	 * to default extensions of known ResultFactory implementing classes
	 * @return the guessed factory
	 */
	private ResultFactory guessFactory(File f){
		String filename = f.getAbsolutePath();
		int extensionPos = filename.lastIndexOf(".");
		String extension = filename.substring(extensionPos + 1);
		Class<? extends ResultFactory> factoryClass = FactoryClasses.BY_EXTENSION.get(extension);
		if (factoryClass == null)
			throw new UnsupportedOperationException(NOT_SUPPORTED_FILE_EXCEPTION
					+ "\nExtension:"+ extension);

		try {
			// ServiceLoader already requires a public no-argument constructor
			return factoryClass.getDeclaredConstructor().newInstance();
		} catch (ReflectiveOperationException e) {
			throw new IllegalStateException("Cannot create " + factoryClass.getName(), e);
		}
	}

	public double getEvalueThreshold() {
		return evalueThreshold;
	}

	@Override
	public Iterator<Result> iterator() {
		return new Iterator<Result>() {
			int currentResult = 0;
			@Override
			public boolean hasNext() {
				return currentResult < results.size();
			}

			@Override
			public Result next() {
				if(!hasNext()){
					throw new NoSuchElementException();
				}
				return results.get(currentResult++);
			}

			@Override
			public void remove() {
				throw new UnsupportedOperationException("The remove operation is not supported by this iterator");
			}
		};
	}
}
