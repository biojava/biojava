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
 * Created on DATE
 *
 */
package org.biojava.nbio.core.sequence;

import org.biojava.nbio.core.exceptions.CompoundNotFoundException;
import org.biojava.nbio.core.sequence.compound.*;
import org.biojava.nbio.core.sequence.features.FeatureInterface;
import org.biojava.nbio.core.sequence.io.DNASequenceCreator;
import org.biojava.nbio.core.sequence.io.FastaReader;
import org.biojava.nbio.core.sequence.io.PlainFastaHeaderParser;
import org.biojava.nbio.core.sequence.location.InsdcParser;
import org.biojava.nbio.core.sequence.location.template.Location;
import org.biojava.nbio.core.sequence.template.AbstractSequence;
import org.biojava.nbio.core.sequence.template.CompoundSet;
import org.biojava.nbio.core.sequence.template.ProxySequenceReader;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import java.io.IOException;
import java.io.InputStream;
import java.net.URL;
import java.util.LinkedHashMap;
import java.util.List;
import org.biojava.nbio.core.sequence.features.Qualifier;
import java.util.Map;

/**
 * The representation of a ProteinSequence
 *
 * @author Scooter Willis
 * @author Paolo Pavan
 */
public class ProteinSequence extends AbstractSequence<AminoAcidCompound> {

	private final static Logger logger = LoggerFactory.getLogger(ProteinSequence.class);

	/*
	 private ArrayList<FeatureInterface<AbstractSequence<AminoAcidCompound>, AminoAcidCompound>> features
	 = new ArrayList<FeatureInterface<AbstractSequence<AminoAcidCompound>, AminoAcidCompound>>();
	 private LinkedHashMap<String, ArrayList<FeatureInterface<AbstractSequence<AminoAcidCompound>, AminoAcidCompound>>> groupedFeatures
	 = new LinkedHashMap<String, ArrayList<FeatureInterface<AbstractSequence<AminoAcidCompound>, AminoAcidCompound>>>();
	 */
	/**
	 * Create a protein from a string
	 *
	 * @param seqString
	 * @throws CompoundNotFoundException
	 */
	public ProteinSequence(String seqString) throws CompoundNotFoundException {
		this(seqString, AminoAcidCompoundSet.getAminoAcidCompoundSet());
	}

	/**
	 * Create a protein from a string with a user defined set of amino acids
	 *
	 * @param seqString
	 * @param compoundSet
	 * @throws CompoundNotFoundException
	 */
	public ProteinSequence(String seqString, CompoundSet<AminoAcidCompound> compoundSet) throws CompoundNotFoundException {
		super(seqString, compoundSet);
	}

	/**
	 * A protein sequence where the storage of the sequence is somewhere else.
	 * Could be loaded from a large Fasta file or via a Uniprot Proxy reader via
	 * Uniprot ID
	 *
	 * @param proxyLoader
	 */
	public ProteinSequence(ProxySequenceReader<AminoAcidCompound> proxyLoader) {
		this(proxyLoader, AminoAcidCompoundSet.getAminoAcidCompoundSet());
	}

	/**
	 * A protein sequence where the storage of the sequence is somewhere else
	 * with user defined set of amino acids. Could be loaded from a large Fasta
	 * file or via a Uniprot Proxy reader via Uniprot ID
	 *
	 * @param proxyLoader
	 * @param compoundSet
	 */
	public ProteinSequence(ProxySequenceReader<AminoAcidCompound> proxyLoader, CompoundSet<AminoAcidCompound> compoundSet) {
		this(proxyLoader, compoundSet, ProteinSequence::getRawParentSequence);
	}

	/**
	 * Fetches the full parent nucleotide sequence for an accession. A seam so tests can run
	 * without calling NCBI.
	 */
	@FunctionalInterface
	interface ParentSequenceFetcher {
		DNASequence fetch(String accession) throws IOException;
	}

	ProteinSequence(ProxySequenceReader<AminoAcidCompound> proxyLoader, CompoundSet<AminoAcidCompound> compoundSet,
			ParentSequenceFetcher parentFetcher) {
		super(proxyLoader, compoundSet);

		// do protein-specific tasks
		// add source if found
		List<FeatureInterface<AbstractSequence<AminoAcidCompound>, AminoAcidCompound>> CDSFeatures = getFeaturesByType("CDS");

		// cases if a protein has more than 1 parent are not supported yet
		if (CDSFeatures.size() == 1) {
			Qualifier codedBy = CDSFeatures.get(0).getQualifiers().get("coded_by").get(0);

			if (codedBy != null) {
				String codedBySeq = codedBy.getValue();

				InsdcParser parser = new InsdcParser(DataSource.GENBANK);
				Location location = parser.parse(codedBySeq);

				String parentDna = getSequence(location, parentFetcher);
				if (parentDna == null) {
					// the fetch failed and was logged: build the protein without a parent
					return;
				}
				try {
					DNASequence dnaSeq = new DNASequence(parentDna, DNACompoundSet.getDNACompoundSet());
					setParentDNASequence(dnaSeq, location.getStart().getPosition(), location.getEnd().getPosition());
				} catch (CompoundNotFoundException e) {
					// TODO is there another solution to handle this exception?
					logger.error("Could not add 'coded_by' parent DNA location feature, unrecognised compounds found in DNA sequence: {}", e.getMessage());
				}
			}
		}

	}

	/**
	 * A Protein sequence can be stand alone or loaded from a transcript
	 * sequence. The design goal is to allow the creation of a Protein sequence
	 * from a Uniprot ID or some other Protein ID that based on cross reference
	 * you should be able to get the GeneSequence that codes for the protein if
	 * the CDS/Gene region is known. From the GeneSequence you should then be
	 * able to get the ChromosomeSequence which then allows you explore flaning
	 * regions of the gene sequences. The framework is in place to do this but
	 * currently hasn't been implement in the reverse direction starting from
	 * the Protein sequence.
	 *
	 * @param parentDNASequence
	 * @param begin
	 * @param end
	 */
	//TODO - Someone needs to check if this is a bug.  Shouldn't a parentDNASequence be something other then AminoAcid?
	//However, due to the derivation of this class, this is the only possible type argument for this parameter...
	public void setParentDNASequence(AbstractSequence<NucleotideCompound> parentDNASequence, Integer begin, Integer end) {
		this.setParentSequence(parentDNASequence);
		setBioBegin(begin);
		setBioEnd(end);
	}

	private static DNASequence getRawParentSequence(String accessId) throws IOException {
		String seqUrlTemplate = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s&rettype=fasta&retmode=text";
		URL url = new URL(String.format(seqUrlTemplate, accessId));

		logger.trace("Getting parent DNA sequence from URL: {}", url.toString());

		InputStream is = url.openConnection().getInputStream();

		FastaReader<DNASequence, NucleotideCompound> parentReader
				= new FastaReader<>(is,
						new PlainFastaHeaderParser<DNASequence, NucleotideCompound>(),
						new DNASequenceCreator(AmbiguityDNACompoundSet.getDNACompoundSet()));
		Map<String, DNASequence> seq = parentReader.process();

		DNASequence parentSeq = null;
		if (seq.size() == 1) {
			parentSeq = seq.values().iterator().next();
		}
		is.close();

		return parentSeq;
	}

	/**
	 * The DNA sequence for a {@code coded_by} location, or null if any part of it could not be
	 * fetched (a partial join would be a wrong sequence, not a shorter one).
	 */
	private static String getSequence(Location cdna, ParentSequenceFetcher parentFetcher) {
		if (!cdna.isComplex()) {
			String accession = cdna.getAccession().getID();
			DNASequence rawParent;
			try {
				rawParent = parentFetcher.fetch(accession);
			} catch (IOException e) {
				logger.error("Caught IOException when getting DNA sequence for id {}. Error: {}", accession, e.getMessage());
				return null;
			}
			if (rawParent == null) {
				logger.error("Could not read a single DNA sequence for id {}", accession);
				return null;
			}
			return cdna.getSubSequence(rawParent).getSequenceAsString();
		} else {
			StringBuilder sb = new StringBuilder();
			for (Location sub : cdna.getSubLocations()) {
				String subSeq = getSequence(sub, parentFetcher);
				if (subSeq == null) {
					return null;
				}
				sb.append(subSeq);
			}
			return sb.toString();
		}
	}

}
