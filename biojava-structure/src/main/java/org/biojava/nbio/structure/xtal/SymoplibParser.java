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
package org.biojava.nbio.structure.xtal;

import org.biojava.nbio.structure.xtal.io.SpaceGroupMapRoot;

import jakarta.xml.bind.JAXBException;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.util.HashMap;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;


/**
 * A class containing static methods to parse the symop.lib file from the
 * CCP4 package. The file contains the transformations belonging to all
 * protein crystallography space groups, plus some non-standard settings.
 * <p>
 * BioJava bundles a copy of <code>symop.lib</code> from
 * <a href="https://gitlab.com/CCP4/libccp4/-/blob/master/data/symop.lib">libccp4</a>
 * (commit a514d5c4, 2019-11-05), unmodified except for a <code>#</code> comment header giving its origin. Space group ids are the CCP4 numbers used there, e.g. 1003 or 5005
 * for non-standard settings.
 *
 * @author duarte_j
 *
 */
public class SymoplibParser {

	private static final String SPACE_GROUPS_FILE = "org/biojava/nbio/structure/xtal/symop.lib";

	private static final Pattern namePat = Pattern.compile(".*\\s([A-Z]+)(\\s'.+')?\\s+'(.+)'.*");

	private static final TreeMap<Integer, SpaceGroup> sgs = parseBundledSymopLib();

	private static final HashMap<String, SpaceGroup> name2sgs = buildNameMap(sgs); // map for lookups based on short names

	/**
	 * Gets the space group for the given standard identifier.
	 * See for example http://en.wikipedia.org/wiki/Space_group
	 * @param id
	 * @return
	 */
	public static SpaceGroup getSpaceGroup(int id) {
		return sgs.get(id);
	}

	/**
	 * Load all SpaceGroup information from the bundled symop.lib.
	 * The file is part of the distribution, so failing to read it means the jar is broken.
	 */
	private static TreeMap<Integer, SpaceGroup> parseBundledSymopLib() {
		InputStream is = SymoplibParser.class.getClassLoader().getResourceAsStream(SPACE_GROUPS_FILE);
		if (is == null) {
			throw new IllegalStateException("Could not find resource " + SPACE_GROUPS_FILE
					+ ". This probably means that your biojava jar file is corrupt or incorrectly built.");
		}
		return parseSymopLib(is);
	}

	private static HashMap<String, SpaceGroup> buildNameMap(TreeMap<Integer, SpaceGroup> map) {
		HashMap<String, SpaceGroup> names = new HashMap<>();
		for (SpaceGroup sg : map.values()) {
			names.put(sg.getShortSymbol(), sg);
			if (sg.getAltShortSymbol() != null) {
				// we add also alternative name to map so we can look it up
				names.put(sg.getAltShortSymbol(), sg);
			}
		}
		return names;
	}

	/**
	 * Load SpaceGroup information from a spacegroups.xml file, the format BioJava bundled before 7.5.0.
	 *
	 * @return a map providing information for all spacegroups
	 * @deprecated BioJava now bundles CCP4's symop.lib: use {@link #getAllSpaceGroups()},
	 * or {@link #parseSymopLib(InputStream)} for another symop.lib file.
	 */
	@Deprecated(since = "7.5.0", forRemoval = true)
	public static TreeMap<Integer, SpaceGroup> parseSpaceGroupsXML(
			InputStream spaceGroupIS) throws IOException, JAXBException {

		String xml = new String(spaceGroupIS.readAllBytes(), StandardCharsets.UTF_8);

		SpaceGroupMapRoot spaceGroups = SpaceGroupMapRoot.fromXML(xml);
		return spaceGroups.getMapProperty();

	}

	/**
	 * Get the space group for the given international short name, using
	 * the PDB format, e.g. 'P 21 21 21' or 'C 1 c 1'
	 * @param shortName
	 * @return the SpaceGroup or null if the shortName is not valid
	 */
	public static SpaceGroup getSpaceGroup(String shortName) {
		if (shortName==null || shortName.length()<=2) return null;

		// PDB uses group "P 1-" for 13 racemic mixture entries (as of Sep2011), e.g. 3e7r
		// they call the space group "P 1-" unusually (symop.lib and everyone else call it "P -1")
		if ("P 1-".equals(shortName)) shortName="P -1";

		// enantiomorphic space groups contain sometime letters indicating glide planes which should always be lower case
		// in some PDB entries like 4gwv they are in upper case, we fix that here: convert any non-first letter to lower case
		shortName = shortName.substring(0, 1)+shortName.substring(1).toLowerCase();

		return name2sgs.get(shortName);
	}

	public static TreeMap<Integer,SpaceGroup> getAllSpaceGroups() {
		return sgs;
	}


	/**
	 * A parser for the symop.lib file provided by CCP4, see
	 * <a href="https://gitlab.com/CCP4/libccp4/-/blob/master/data/symop.lib">libccp4</a>.
	 * BioJava already bundles a copy (see {@link #getAllSpaceGroups()}); use this method to read a different one.
	 * The returned space groups are not added to the lookups done by {@link #getSpaceGroup(String)}.
	 * Lines starting with <code>#</code> and blank lines are skipped.
	 *
	 * @param symoplibIS the symop.lib contents; the stream is closed after reading
	 * @return the space groups keyed by CCP4 number
	 * @throws UncheckedIOException if the stream cannot be read
	 */
	public static TreeMap<Integer,SpaceGroup> parseSymopLib(InputStream symoplibIS) {
		TreeMap<Integer, SpaceGroup> map = new TreeMap<>();
		try {
			BufferedReader br = new BufferedReader(new InputStreamReader(symoplibIS, StandardCharsets.US_ASCII));
			String line;
			SpaceGroup currentSG = null;
			while ((line=br.readLine())!=null) {
				if (line.startsWith("#") || line.isBlank()) {
					continue; // not part of CCP4's format: lets the bundled copy carry its attribution
				}
				if (!line.startsWith(" ")) {
					int idxFirstSpace = line.indexOf(' ');
					int idxSecondSpace = line.indexOf(' ',idxFirstSpace+1);
					int idxThirdSpace = line.indexOf(' ',idxSecondSpace+1);
					int id = Integer.parseInt(line.substring(0, idxFirstSpace));
					int multiplicity = Integer.parseInt(line.substring(idxFirstSpace+1, idxSecondSpace));
					int primitiveMultiplicity = Integer.parseInt(line.substring(idxSecondSpace+1, idxThirdSpace));
					Matcher m = namePat.matcher(line);
					String shortSymbol = null;
					String altShortSymbol = null;
					String brav = null;
					if (m.matches()) {
						brav = m.group(1);
						altShortSymbol = m.group(2); // null if there is no match
						if (altShortSymbol!=null) altShortSymbol = altShortSymbol.trim().replace("'", "");
						shortSymbol = m.group(3);
					}
					currentSG = new SpaceGroup(id, multiplicity, primitiveMultiplicity, shortSymbol, altShortSymbol, BravaisLattice.getByName(brav));
					map.put(id, currentSG);
				} else {
					currentSG.addTransformation(line.trim());
				}
			}
			br.close();

		} catch (IOException e) {
			throw new UncheckedIOException("Can't read symop.lib file", e);
		}

		for (SpaceGroup sg:map.values()) {
			sg.initializeCellTranslations();
		}
		return map;
	}


}
