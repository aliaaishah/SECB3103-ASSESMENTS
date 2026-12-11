"""Lab 1 functions: retrieve a protein record and run the basic sequence analysis."""
from Bio import Entrez, SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from src.config import ENTREZ_EMAIL


def retrieve_data(id):
    """Retrieve the FASTA record of a UniProt/NCBI protein id and return it (SeqRecord)."""
    Entrez.email = ENTREZ_EMAIL
    with Entrez.efetch(db="protein", id=id, rettype="fasta", retmode="text") as handle:
        return SeqIO.read(handle, "fasta")


def get_basic_analysis(sequence):
    """Length, amino-acid composition, molecular weight (Da) and isoelectric point."""
    seq = str(sequence)
    analysis = ProteinAnalysis(seq)
    return {
        "length": len(seq),
        "composition": analysis.count_amino_acids(),
        "molecular_weight": analysis.molecular_weight(),
        "isoelectric_point": analysis.isoelectric_point(),
    }
