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
package org.biojava.nbio.structure.align.tmalign;

import java.util.ArrayList;
import java.util.List;

import org.biojava.nbio.structure.align.ce.ConfigStrucAligParams;

/**
 * Parameters for TM-align. The defaults match the TM-align program run
 * without options.
 *
 * @since 7.5.0
 */
public class TmAlignParameters implements ConfigStrucAligParams {

	private boolean fast;
	private boolean normalizeByAverageLength;
	private double normalizationLength;
	private double d0;

	public TmAlignParameters() {
		reset();
	}

	@Override
	public void reset() {
		fast = false;
		normalizeByAverageLength = false;
		normalizationLength = 0;
		d0 = 0;
	}

	/**
	 * @return whether to use the fast, less accurate search (TM-align's
	 *         {@code -fast})
	 */
	public Boolean getFast() {
		return fast;
	}

	public void setFast(Boolean fast) {
		this.fast = fast;
	}

	/**
	 * @return whether to also compute the TM-score normalized by the average
	 *         length of the two chains (TM-align's {@code -a T})
	 */
	public Boolean getNormalizeByAverageLength() {
		return normalizeByAverageLength;
	}

	public void setNormalizeByAverageLength(Boolean normalizeByAverageLength) {
		this.normalizeByAverageLength = normalizeByAverageLength;
	}

	/**
	 * @return the length to also normalize the TM-score by (TM-align's
	 *         {@code -u}), or 0 for none
	 */
	public Double getNormalizationLength() {
		return normalizationLength;
	}

	public void setNormalizationLength(Double normalizationLength) {
		this.normalizationLength = normalizationLength;
	}

	/**
	 * @return the d0 to also compute a TM-score with (TM-align's {@code -d}),
	 *         or 0 for none. It also sets the distance cutoff for ':' in the
	 *         alignment markers.
	 */
	public Double getD0() {
		return d0;
	}

	public void setD0(Double d0) {
		this.d0 = d0;
	}

	@Override
	public List<String> getUserConfigParameters() {
		List<String> params = new ArrayList<>();
		params.add("Fast");
		params.add("NormalizeByAverageLength");
		params.add("NormalizationLength");
		params.add("D0");
		return params;
	}

	@Override
	public List<String> getUserConfigParameterNames() {
		List<String> params = new ArrayList<>();
		params.add("Fast mode");
		params.add("Normalize by average length");
		params.add("Normalization length");
		params.add("d0");
		return params;
	}

	@Override
	@SuppressWarnings("rawtypes")
	public List<Class> getUserConfigTypes() {
		List<Class> params = new ArrayList<>();
		params.add(Boolean.class);
		params.add(Boolean.class);
		params.add(Double.class);
		params.add(Double.class);
		return params;
	}

	@Override
	public List<String> getUserConfigHelp() {
		List<String> params = new ArrayList<>();
		params.add("Use the fast search (fTM-align), which is less accurate");
		params.add("Also compute the TM-score normalized by the average length of the two chains");
		params.add("Also compute the TM-score normalized by this length (0 for none)");
		params.add("Also compute the TM-score with this d0 (0 for none)");
		return params;
	}

	@Override
	public String toString() {
		return "TmAlignParameters [fast=" + fast + ", normalizeByAverageLength="
				+ normalizeByAverageLength + ", normalizationLength=" + normalizationLength
				+ ", d0=" + d0 + "]";
	}
}
