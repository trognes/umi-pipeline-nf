"""
This is a modified version of the code present in:
https://github.com/nanoporetech/pipeline-umi-amplicon/blob/master/lib/umi_amplicon_tools/extract_umis.py
"""

import argparse
import logging
import os

import edlib
import pysam
import sys


def parse_args(argv):
    """
    Commandline parser

    :param argv: Command line arguments
    :type argv: List
    """
    usage = "Command line interface to telemap"
    parser = argparse.ArgumentParser(
        description=usage, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "-l",
        "--log",
        dest="log",
        choices=[
            "DEBUG",
            "INFO",
            "WARNING",
            "ERROR",
            "CRITICAL",
            "debug",
            "info",
            "warning",
            "error",
            "critical",
        ],
        default="INFO",
        help="Print debug information",
    )
    parser.add_argument(
        "--max_error",
        dest="MAX_ERROR",
        type=int,
        default=2,
        help="Max edit distance for UMI",
    )
    parser.add_argument(
        "--adapter_length",
        dest="ADAPTER_LENGTH",
        type=int,
        default=200,
        help="Length of adapter",
    )
    parser.add_argument(
        "-t",
        "--threads",
        dest="THREADS",
        type=int,
        default=1,
        help="Number of threads."
    )
    parser.add_argument(
        "--tsv",
        dest="TSV",
        action="store_true",
        help="write TSV output file"
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="OUT",
        type=str,
        required=False,
        help="Output directory"
    )
    parser.add_argument(
        "--output_filename",
        dest="OUT_FILENAME",
        type=str,
        required=False,
        help="Output filename"
    )
    parser.add_argument(
        "--output_format",
        dest="OUT_FORMAT",
        type=str,
        help="Choose fastq or fasta",
        default="fasta"
    )
    parser.add_argument(
        "--fwd_umi",
        dest="FWD_UMI",
        type=str,
        default="TTTVVVVTTVVVVTTVVVVTTVVVVTTT",
        help="Forward UMI sequence",
    )
    parser.add_argument(
        "--rev_umi",
        dest="REV_UMI",
        type=str,
        default="AAABBBBAABBBBAABBBBAABBBBAAA",
        help="Reverse UMI sequence",
    )
    parser.add_argument(
        "INPUT_FA",
        type=str,
        default="/dev/stdin",
        help="Filtered Reads"
    )
    parser.add_argument(
        "--fwd_primer",
        dest="FWD_PRIMER",
        type=str,
        default="GTATCGTGTAGAGACTGCGTAGG",
        help="Forward primer sequence"
    )
    parser.add_argument(
        "--rev_primer",
        dest="REV_PRIMER",
        type=str,
        default="AGTGATCGAGTCAGTGCGAGTG",
        help="Reverse primer sequence"
    )
    parser.add_argument(
        "--umi_ends",
        dest="UMI_ENDS",
        choices=["both", "forward", "reverse"],
        default="both",
        help="Which UMIs make the tag: both, or only the forward or the reverse one",
    )
    parser.add_argument(
        "--context_errors",
        dest="CONTEXT_ERRORS",
        type=int,
        default=6,
        help="Max edit distance for a context sequence; a read without a context at both ends is skipped",
    )
    parser.add_argument(
        "--use_context",
        dest="USE_CONTEXT",
        action="store_true",
        help="Use a context primer sequence to locate the UMIs"
    )

    args = parser.parse_args(argv)

    return args


def clip_entry(entry, umi_start_fwd, umi_start_rev, adapter_length, format):
    clip_fwd = umi_start_fwd
    clip_rev = umi_start_rev - adapter_length

    entry.sequence = entry.sequence[clip_fwd : clip_rev]

    if format == "fastq":
        entry.quality = entry.quality[clip_fwd : clip_rev]


    return entry

EQUALITIES = [
    ("M", "A"), ("M", "C"), ("R", "A"), ("R", "G"), ("W", "A"), ("W", "T"), ("S", "C"), ("S", "G"),
    ("Y", "C"), ("Y", "T"), ("K", "G"), ("K", "T"), ("V", "A"), ("V", "C"), ("V", "G"), ("H", "A"),
    ("H", "C"), ("H", "T"), ("D", "A"), ("D", "G"), ("D", "T"), ("B", "C"), ("B", "G"), ("B", "T"),
    ("N", "A"), ("N", "C"), ("N", "G"), ("N", "T"), ("m", "a"), ("m", "c"), ("r", "a"), ("r", "g"),
    ("w", "a"), ("w", "t"), ("s", "c"), ("s", "g"), ("y", "c"), ("y", "t"), ("k", "g"), ("k", "t"),
    ("v", "a"), ("v", "c"), ("v", "g"), ("h", "a"), ("h", "c"), ("h", "t"), ("d", "a"), ("d", "g"),
    ("d", "t"), ("b", "c"), ("b", "g"), ("b", "t"), ("n", "a"), ("n", "c"), ("n", "g"), ("n", "t"),
    ("a", "A"), ("c", "C"), ("t", "T"), ("g", "G")
]


def extract_umi_context(window_seq, window_qual, context, pattern, max_edit_dist, max_context_dist, format):
    """
    The UMI next to a context sequence.

    ``window_seq`` is one end of a read, oriented so that a construct reads
    context, then UMI, from the read's end inwards: the start of the read as
    it is, the end of the read reverse-complemented. ``context`` and
    ``pattern`` are given as synthesized.

    The context must be found within ``max_context_dist`` edits, or the read
    has no construct at this end and nothing is returned. The UMI is then the
    bases directly after the context, as many as fit the pattern best, and
    must fit it within ``max_edit_dist`` edits. It is taken by its place and
    not searched for: a pattern of mostly N fits almost anywhere.
    """
    # Step 1: the context
    context_result = edlib.align(
        context,
        window_seq,
        task="locations",
        mode="HW",
        k=max_context_dist,
        additionalEqualities=EQUALITIES
    )
    if context_result["editDistance"] == -1:
        return None, None, None, None

    umi_start = context_result["locations"][0][1] + 1

    # Step 2: the UMI, from the base after the context
    following = window_seq[umi_start : umi_start + len(pattern) + max_edit_dist]
    if not following:
        return None, None, None, None

    umi_result = edlib.align(
        pattern,
        following,
        task="locations",
        mode="SHW",
        k=max_edit_dist,
        additionalEqualities=EQUALITIES
    )
    if umi_result["editDistance"] == -1:
        return None, None, None, None

    # of several equally good ends, the one nearest the pattern's length
    umi_length = min(
        (end + 1 for _, end in umi_result["locations"]),
        key=lambda length: abs(length - len(pattern))
    )
    umi_seq = following[:umi_length]
    umi_qual = window_qual[umi_start : umi_start + umi_length] if format == "fastq" else None

    return umi_result["editDistance"], umi_seq, umi_qual, umi_start

def extract_umi(query_seq, query_qual, pattern, max_edit_dist, format, direction):
    umi_qual = None
    equalities = [("M", "A"), ("M", "C"), ("R", "A"), ("R", "G"), ("W", "A"), ("W", "T"), ("S", "C"), ("S", "G"), ("Y", "C"), ("Y", "T"), ("K", "G"), ("K", "T"), ("V", "A"), ("V", "C"),
                  ("V", "G"), ("H", "A"), ("H", "C"), ("H", "T"), ("D", "A"), ("D", "G"), ("D", "T"), ("B", "C"), ("B", "G"), ("B", "T"), ("N", "A"), ("N", "C"), ("N", "G"), ("N", "T"),
                  ("m", "a"), ("m", "c"), ("r", "a"), ("r", "g"), ("w", "a"), ("w", "t"), ("s", "c"), ("s", "g"), ("y", "c"), ("y", "t"), ("k", "g"), ("k", "t"), ("v", "a"), ("v", "c"),
                  ("v", "g"), ("h", "a"), ("h", "c"), ("h", "t"), ("d", "a"), ("d", "g"), ("d", "t"), ("b", "c"), ("b", "g"), ("b", "t"), ("n", "a"), ("n", "c"), ("n", "g"), ("n", "t"),
                  ("a", "A"), ("c", "C"), ("t", "T"), ("g", "G")]

    result = edlib.align(
        pattern,
        query_seq,
        task="path",
        mode="HW",
        k=max_edit_dist,
        additionalEqualities=equalities,
    )
    if result["editDistance"] == -1:
        return None, None, None, None

    edit_dist = result["editDistance"]
    locs = result["locations"][0]
    umi_start_pos = locs[0]
    umi_end_pos = locs[1] + 1
    umi_seq = query_seq[umi_start_pos:umi_end_pos]

    if direction == "fwd":
        clip_position = umi_start_pos
    else:
        clip_position = umi_end_pos

    if format == "fastq":
        umi_qual = query_qual[umi_start_pos:umi_end_pos]

    return edit_dist, umi_seq, umi_qual, clip_position

def extract_adapters(entry, adapter_length, format):
    read_5p_seq = None
    read_5p_qual = None
    read_3p_seq = None
    read_3p_qual = None

    if len(entry.sequence) > adapter_length:
        read_5p_seq = entry.sequence[:adapter_length].upper()
        read_3p_seq = entry.sequence[-adapter_length:].upper()

        if format == "fastq":
            read_5p_qual = entry.quality[:adapter_length]
            read_3p_qual = entry.quality[-adapter_length:]

    return read_5p_seq, read_3p_seq, read_5p_qual, read_3p_qual


def get_read_name(entry):
    return entry.name.split(";")[0]


def get_read_strand(entry):
    """The strand the mapping recorded in the read's name, or None."""
    strand = entry.name.split("strand=")
    if len(strand) > 1:
        return strand[1].split(";")[0]
    return None


def context_distance(window_seq, context):
    result = edlib.align(context, window_seq, task="distance", mode="HW",
                         additionalEqualities=EQUALITIES)
    return result["editDistance"]


def strand_from_contexts(read_5p_seq, read_3p_seq, fwd_context, rev_context):
    """
    The strand of a read without a recorded one, such as a consensus read:
    the orientation in which the two contexts fit its two ends best. A plus
    strand read starts with the forward context and ends with the reverse
    one reverse-complemented; a minus strand read the other way round.
    """
    end = rev_comp(read_3p_seq)
    plus = context_distance(read_5p_seq, fwd_context) + context_distance(end, rev_context)
    minus = context_distance(read_5p_seq, rev_context) + context_distance(end, fwd_context)
    return "+" if plus <= minus else "-"


def select_umis(first, second, umi_ends):
    """
    The tag from its two parts, in the molecule's orientation: the forward
    UMI, then the reverse one as it reads at the end of a plus-strand read.
    With umi_ends "forward" or "reverse" the tag is that part alone.
    """
    if umi_ends == "forward":
        return first
    if umi_ends == "reverse":
        return second
    return first + second


def combine_umis_fasta(seq_5p, seq_3p, strand, umi_ends="both"):
    if strand == "+":
        return select_umis(seq_5p, seq_3p, umi_ends)
    else:
        return select_umis(rev_comp(seq_3p), rev_comp(seq_5p), umi_ends)


def combine_umis_fastq(seq_5p, seq_3p, qual_5p, qual_3p, strand, umi_ends="both"):
    if strand == "+":
        return select_umis(seq_5p, seq_3p, umi_ends), select_umis(qual_5p, qual_3p, umi_ends)
    else:
        return (select_umis(rev_comp(seq_3p), rev_comp(seq_5p), umi_ends),
                select_umis(rev_comp_qual(qual_3p), rev_comp_qual(qual_5p), umi_ends))


def write_fasta(
    entry,
    strand,
    result_5p_fwd_umi_dist,
    result_3p_rev_umi_dist,
    result_5p_fwd_umi_seq,
    result_3p_rev_umi_seq,
    out,
    umi_ends="both",
):
    seq = combine_umis_fasta(result_5p_fwd_umi_seq,
                             result_3p_rev_umi_seq, strand, umi_ends)
    print(
        ">{};strand={};umi_fwd_dist={};umi_rev_dist={};umi_fwd_seq={};umi_rev_seq={};seq={}".format(
            entry.name,
            strand,
            result_5p_fwd_umi_dist,
            result_3p_rev_umi_dist,
            result_5p_fwd_umi_seq,
            result_3p_rev_umi_seq,
            entry.sequence,
        ),
        file=out,
    )
    print(seq, file=out)


def write_fastq(
    entry,
    strand,
    result_5p_fwd_umi_dist,
    result_3p_rev_umi_dist,
    result_5p_fwd_umi_seq,
    result_3p_rev_umi_seq,
    result_5p_fwd_umi_qual,
    result_3p_rev_umi_qual,
    out_f,
    umi_ends="both",
):
    seq, qual = combine_umis_fastq(result_5p_fwd_umi_seq, result_3p_rev_umi_seq,
                                   result_5p_fwd_umi_qual, result_3p_rev_umi_qual, strand, umi_ends)
    print(
        "@{};strand={};umi_fwd_dist={};umi_rev_dist={};umi_fwd_seq={};umi_rev_seq={};seq={};qual={}".format(
            entry.name,
            strand,
            result_5p_fwd_umi_dist,
            result_3p_rev_umi_dist,
            result_5p_fwd_umi_seq,
            result_3p_rev_umi_seq,
            entry.sequence,
            entry.quality
        ),
        file=out_f,
    )
    print(seq, file=out_f)
    print("+", file=out_f)
    print(qual, file=out_f)


def write_tsv(
        output_folder,
        output_file_name,
        max_pattern_dist,
        strand_stats,
        n_total,
        n_both_umi):

    fwd_rev_ratio = -1
    perc = -1.0
    if strand_stats["-"]:
        fwd_rev_ratio = strand_stats["+"] / strand_stats["-"]
    logging.info(
        "Found {} fwd and {} rev reads (ratio: {})".format(
            strand_stats["+"], strand_stats["-"], fwd_rev_ratio
        )
    )
    if n_total:
        perc = 100.0 * n_both_umi / n_total
        logging.info(
            "{}% of reads contained both UMIs with max {} mismatches".format(
                perc, max_pattern_dist
            )
        )
    tsv_file = os.path.join(output_folder, "{}.tsv".format(output_file_name))
    with open(tsv_file, "w") as tsv_f:
        print(
            "output_file",
            "max_pattern_distance",
            "detected_forward_strands",
            "detected_reverse_strands",
            "ratio_fwd_rvs",
            "total_reads",
            "included_reads",
            "percent_of_total_reads",
            sep="\t",
            file=tsv_f
        )
        print(
            output_file_name,
            max_pattern_dist,
            strand_stats["+"],
            strand_stats["-"],
            fwd_rev_ratio,
            n_total,
            n_both_umi,
            perc,
            file=tsv_f,
            sep="\t"
        )


def extract_umis(
    args
):
    adapter_length = args.ADAPTER_LENGTH
    max_pattern_dist = args.MAX_ERROR
    output_folder = args.OUT
    tsv = args.TSV
    input_file = args.INPUT_FA
    # Upper case throughout: the equalities below do not join an upper-case
    # code to a lower-case base, and rev_comp complements upper case only.
    umi_fwd = args.FWD_UMI.upper()
    umi_rev = args.REV_UMI.upper()
    fwd_primer = args.FWD_PRIMER.upper()
    rev_primer = args.REV_PRIMER.upper()
    use_context = args.USE_CONTEXT
    umi_ends = args.UMI_ENDS
    max_context_dist = args.CONTEXT_ERRORS
    output_file_name = args.OUT_FILENAME
    format = args.OUT_FORMAT

    output_file = os.path.join(
        output_folder, "{}.{}".format(output_file_name, format))

    n_total = 0
    n_both_umi = 0
    strand_stats = {"+": 0, "-": 0}
    with pysam.FastxFile(input_file) as fh, open(output_file, "w") as out:
        for entry in fh:
            strand = get_read_strand(entry)
            entry.name = get_read_name(entry)
            n_total += 1

            read_5p_seq, read_3p_seq, read_5p_qual, read_3p_qual = extract_adapters(
                entry, adapter_length, format
            )

            if read_5p_seq is None or read_3p_seq is None:
                continue

            if strand is None:
                # Without a recorded strand -- consensus reads -- the strand
                # follows from the contexts when they are used. Otherwise the
                # read is taken as it comes, as before.
                if use_context:
                    strand = strand_from_contexts(read_5p_seq, read_3p_seq, fwd_primer, rev_primer)
                else:
                    strand = "+"

            strand_stats[strand] += 1

            if use_context:
                # A read shows the construct of its far end reverse-complemented,
                # and a read of the minus strand starts with the reverse
                # construct. The end of the read is therefore turned around
                # before it is searched, and what is searched for at which end
                # follows the strand. umi_rev is given as it reads at the end of
                # a plus-strand read, so its reverse complement is the pattern as
                # synthesized.
                constructs = [(fwd_primer, umi_fwd), (rev_primer, rev_comp(umi_rev))]
                if strand == "-":
                    constructs.reverse()
                (context_5p, pattern_5p), (context_3p, pattern_3p) = constructs

                result_5p_fwd_umi_dist, result_5p_fwd_umi_seq, result_5p_fwd_umi_qual, umi_start_fwd = extract_umi_context(
                    read_5p_seq, read_5p_qual, context_5p, pattern_5p, max_pattern_dist, max_context_dist, format
                )
                result_3p_rev_umi_dist, result_3p_rev_umi_seq, result_3p_rev_umi_qual, umi_start_rev = extract_umi_context(
                    rev_comp(read_3p_seq), read_3p_qual[::-1] if format == "fastq" else None,
                    context_3p, pattern_3p, max_pattern_dist, max_context_dist, format
                )
                # back to how it reads on the read
                if result_3p_rev_umi_seq:
                    result_3p_rev_umi_seq = rev_comp(result_3p_rev_umi_seq)
                    if format == "fastq":
                        result_3p_rev_umi_qual = result_3p_rev_umi_qual[::-1]
            else:
                # Extract fwd UMI
                result_5p_fwd_umi_dist, result_5p_fwd_umi_seq, result_5p_fwd_umi_qual, umi_start_fwd = extract_umi(
                    read_5p_seq, read_5p_qual, umi_fwd, max_pattern_dist, format, "fwd"
                )
                # Extract rev UMI
                result_3p_rev_umi_dist, result_3p_rev_umi_seq, result_3p_rev_umi_qual, umi_start_rev = extract_umi(
                    read_3p_seq, read_3p_qual, umi_rev, max_pattern_dist, format, "rev"
                )

            if not result_5p_fwd_umi_seq or not result_3p_rev_umi_seq:
                continue

            #clipped_entry = clip_entry(
            #    entry, umi_start_fwd, umi_start_rev, adapter_length, format
            #)
            clipped_entry = entry

            n_both_umi += 1

            if format == "fasta":
                write_fasta(
                    clipped_entry,
                    strand,
                    result_5p_fwd_umi_dist,
                    result_3p_rev_umi_dist,
                    result_5p_fwd_umi_seq,
                    result_3p_rev_umi_seq,
                    out,
                    umi_ends
                )

            if format == "fastq":
                write_fastq(
                    clipped_entry,
                    strand,
                    result_5p_fwd_umi_dist,
                    result_3p_rev_umi_dist,
                    result_5p_fwd_umi_seq,
                    result_3p_rev_umi_seq,
                    result_5p_fwd_umi_qual,
                    result_3p_rev_umi_qual,
                    out,
                    umi_ends
                )

        if tsv:
            write_tsv(
                output_folder,
                output_file_name,
                max_pattern_dist,
                strand_stats,
                n_total,
                n_both_umi
            )


def reverse_quality(sign):
    n_total_qual_signs = 32 + 126
    return chr(n_total_qual_signs - sign)


def rev_comp_qual(seq_qual):
    return "".join(reverse_quality(ord(element)) for element in reversed(seq_qual))


def rev_comp(seq):
    complement = {
        "A": "T", "C": "G", "G": "C", "T": "A",
        "R": "Y", "Y": "R", "K": "M", "M": "K", "B": "V", "V": "B", "D": "H", "H": "D",
    }
    return "".join(complement.get(base, base) for base in reversed(seq))


def main(argv=sys.argv[1:]):
    """
    Basic command line interface to telemap.

    :param argv: Command line arguments
    :type argv: list
    :return: None
    :rtype: NoneType
    """
    args = parse_args(argv=argv)

    numeric_level = getattr(logging, args.log.upper(), None)
    if not isinstance(numeric_level, int):
        raise ValueError("Invalid log level: %s" % args.log.upper())
    logging.basicConfig(level=numeric_level, format="%(message)s")

    extract_umis(args)


if __name__ == "__main__":
    main()
