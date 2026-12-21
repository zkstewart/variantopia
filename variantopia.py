#!/usr/bin/env python3

# variantopia.py provides an interace to several tools intended to
# work with variants in VCF or MSA or any other relevant file format.
# Copyright (C) 2026 Zachary Kenneth Stewart

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import os, argparse, sys

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from modules.validation import validate_k, validate_k_check, validate_k_design, validate_k_autodesign, \
    validate_m, \
    validate_m_plot, validate_m_plot_stats, validate_m_plot_alignment, \
    validate_m_report, validate_m_report_pv, validate_m_report_ps, \
    validate_pan, validate_pan_paint, validate_pan_plot, validate_pan_plot_inherit, validate_pan_plot_het, \
    validate_pan_plot_paint, \
    validate_pl, validate_pl_filter, validate_pl_king, validate_pl_pca, validate_pl_prune, validate_pl_qc, \
    validate_sa, validate_sa_calibrate, validate_sa_gwas, validate_sa_summarise, \
    validate_v, validate_v_panel, validate_v_plot, validate_v_relabel, validate_v_stats, validate_v_filter, \
    validate_v_to, validate_v_to_cf, validate_v_to_geno, validate_v_to_msa, validate_v_to_plink, validate_v_to_pos, validate_v_to_table, \
    validate_v_cn, validate_v_cn_plot
from modules.kasp import kasp_check, kasp_design, kasp_autodesign
from modules.msa import msa_to_variant_report, msa_to_sequence_report
from modules.msaplot import msa_plot_stats, msa_plot_alignment
from modules.pangenome import pan_paint, pan_plot_inherit, pan_plot_het
from modules.pangenomeplot import pan_plot_paint
from modules.plink import plink_filter, plink_king, plink_pca, plink_prune, plink_qc
from modules.saige import saige_calibrate, saige_gwas, saige_summarise
from modules.vcf import vcf_stats, vcf_relabel, vcf_filter
from modules.panel import vcf_panel
from modules.vcfcopynum import copynum_plot
from modules.vcfplot import vcf_plot
from modules.vcfto import vcf_to_cf, vcf_to_geno, vcf_to_msa, vcf_to_plink, vcf_to_pos, vcf_to_table
from _version import __version__

def main():
    usage = """%(prog)s encapsulates a variety of variant analysis tools for
    predicting or working with variants in VCF format.
    """
    # Establish main parser
    p = argparse.ArgumentParser()
    
    # Set arguments shared by subparsers
    p.add_argument("-v", "--version",
                   action="version",
                   version="variantopia.py {version}".format(version=__version__))
    
    # Establish subparsers
    subParentParser = argparse.ArgumentParser(description=usage)
    subParentParser.add_argument("-v", "--version",
                                 action="version",
                                 version="variantopia.py {version}".format(version=__version__))
    
    subparsers = subParentParser.add_subparsers(dest="mode",
                                                required=True)
    
    # BayeScan mode
    bparser = subparsers.add_parser("bayescan",
                                    parents=[p],
                                    add_help=False,
                                    help="Handle BayeScan data")
    bparser.set_defaults(func=bmain)
    
    # KASP subparser
    kparser = subparsers.add_parser("kasp",
                                    parents=[p],
                                    add_help=False,
                                    help="KASP marker analysis")
    kparser.set_defaults(func=kmain)
    
    subKaspParsers = kparser.add_subparsers(dest="kaspMode",
                                            required=True)
    
    # KASP > check mode
    kcheckparser = subKaspParsers.add_parser("check",
                                             parents=[p],
                                             add_help=False,
                                             help="Map KASP markers to a genome and assess diagnosticity in a VCF")
    kcheckparser.set_defaults(func=kmain)
    
    kcheckparser.add_argument("-i", dest="markersFile",
                              required=True,
                              help="""Location of tab-separated KASP markers file (header optional);
                              column 1 is the KASP sequence (e.g. '...[A/T]...', '...[W]...',
                              '...A/T...', or an indel '...[ACGTT/-]...'), and optional columns
                              2 and 3 give a known scaffold and position""")
    kcheckparser.add_argument("-f", dest="fastaFile",
                              required=True,
                              help="Location of reference genome FASTA file")
    kcheckparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Location to write output TSV file")
    kcheckparser.add_argument("--vcf", dest="vcfFile",
                              required=False,
                              help="""Optionally, specify an indexed VCF/BCF file to add per-sample
                              predicted allele calls, flanking variants, and diagnostic verdicts""",
                              default=None)
    kcheckparser.add_argument("--vcfPrefix", dest="vcfPrefix",
                              required=False,
                              help="""Optionally, specify a prefix converting genome scaffold names
                              into VCF CHROM names; default is to auto-detect direct matches or
                              pangenome '#<chrom>' suffixes (e.g. 'reference#0#')""",
                              default=None)
    kcheckparser.add_argument("--minMAPQ", dest="minMAPQ",
                              required=False,
                              type=int,
                              help="""Optionally, specify the minimum MAPQ below which primary hits
                              are reported as 'multi'; default == 1""",
                              default=1)
    kcheckparser.add_argument("--maxNM", dest="maxNM",
                              required=False,
                              type=int,
                              help="""Optionally, specify the maximum number of mismatches plus
                              indel bases outside the marker allele above which primary hits are
                              reported as 'poor' (IUPAC codes matching the genome do not count);
                              default == 10""",
                              default=10)
    kcheckparser.add_argument("--window", dest="window",
                              required=False,
                              type=int,
                              help="""Optionally, specify the known-position check tolerance in bp;
                              default == 10""",
                              default=10)
    kcheckparser.add_argument("--allHits", dest="allHits",
                              required=False,
                              action="store_true",
                              help="Optionally, also output secondary and supplementary hits",
                              default=False)
    kcheckparser.add_argument("--noExact", dest="noExact",
                              required=False,
                              action="store_true",
                              help="""Optionally, skip the IUPAC-aware exact-search fallback for
                              markers unmapped by minimap2""",
                              default=False)
    kcheckparser.add_argument("--threads", dest="threads",
                              required=False,
                              type=int,
                              help="""Optionally, specify the number of threads to use with
                              minimap2; default == 1""",
                              default=1)
    kcheckparser.add_argument("--minimap2", dest="minimap2",
                              required=False,
                              help="""Optionally, specify the location of the minimap2 executable
                              if it is not discoverable in your system PATH""",
                              default=None)
    
    # Arguments shared by KASP design and autodesign modes
    kDesignShared = argparse.ArgumentParser(add_help=False)
    kDesignShared.add_argument("-i", dest="vcfFile",
                               required=True,
                               help="Location of indexed VCF/BCF file containing sample genotypes")
    kDesignShared.add_argument("-f", dest="fastaFile",
                               required=True,
                               help="Location of reference genome FASTA file")
    kDesignShared.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="""Location to write output TSV file of designed KASP markers
                               (first three columns are compatible with 'kasp check')""")
    kDesignShared.add_argument("--groups", dest="groupsFile",
                               required=False,
                               help="""Optionally, specify a two-column TSV file assigning VCF
                               sample names (left) to group 1, group 2, or 0 to ignore (right);
                               if omitted, the VCF must contain exactly two samples""",
                               default=None)
    kDesignShared.add_argument("--bam", dest="bamFiles",
                               required=False,
                               nargs="+",
                               help="""Optionally, specify one or more indexed BAM files for
                               short-read samples (matched to VCF samples via @RG SM tags or
                               filename) to verify read depth, MAPQ, soft-clipping, and pileup
                               purity across marker flanks""",
                               default=[])
    kDesignShared.add_argument("--extraGenomes", dest="extraGenomes",
                               required=False,
                               nargs="+",
                               help="""Optionally, specify one or more additional haploid genome
                               or haplotype FASTA files (e.g. parental haplotypes) to check
                               candidate marker uniqueness against alongside -f""",
                               default=[])
    kDesignShared.add_argument("--vcfPrefix", dest="vcfPrefix",
                               required=False,
                               help="""Optionally, specify a prefix converting genome scaffold names
                               into VCF/BAM contig names; default is to auto-detect direct matches
                               or pangenome '#<chrom>' suffixes (e.g. 'reference#0#')""",
                               default=None)
    kDesignShared.add_argument("--vtypes", dest="variantTypes",
                               required=False,
                               nargs="+",
                               choices=["snp", "indel"],
                               help="""Optionally, specify one or more variant types to consider
                               when designing markers; default is 'snp indel'""",
                               default=["snp", "indel"])
    kDesignShared.add_argument("--minSuitability", dest="minSuitability",
                               required=False,
                               type=float,
                               help="""Optionally, specify the minimum suitability ratio
                               (0 < x <= 1) required for each group individually; default == 1.0""",
                               default=1.0)
    kDesignShared.add_argument("--minFlank", dest="minFlank",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum flanking sequence length
                               (bp) required on each side of the variant; default == 50""",
                               default=50)
    kDesignShared.add_argument("--maxFlank", dest="maxFlank",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum flanking sequence length
                               (bp) on each side; flanks extend adaptively from --minFlank up to
                               --maxFlank, stopping before harmful variants or BAM anomalies;
                               default == 100""",
                               default=100)
    kDesignShared.add_argument("--clearFlank", dest="clearFlank",
                               required=False,
                               type=int,
                               help="""Optionally, specify the core distance (bp) immediately
                               adjacent to the variant that must be free of polymorphic SNPs on at
                               least one discriminating flank; default == 20""",
                               default=20)
    kDesignShared.add_argument("--maxFlankSNPs", dest="maxFlankSNPs",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum number of IUPAC-masked
                               polymorphic SNPs allowed per flank; default == 5""",
                               default=5)
    kDesignShared.add_argument("--minIndelLen", dest="minIndelLen",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum length difference (bp) for
                               indel markers; default == 1""",
                               default=1)
    kDesignShared.add_argument("--maxIndelLen", dest="maxIndelLen",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum length difference (bp) for
                               indel markers; default == 20""",
                               default=20)
    kDesignShared.add_argument("--minGC", dest="minGC",
                               required=False,
                               type=float,
                               help="""Optionally, specify the minimum flank GC percentage;
                               default == 25.0""",
                               default=25.0)
    kDesignShared.add_argument("--maxGC", dest="maxGC",
                               required=False,
                               type=float,
                               help="""Optionally, specify the maximum flank GC percentage;
                               default == 65.0""",
                               default=65.0)
    kDesignShared.add_argument("--maxHomopolymer", dest="maxHomopolymer",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum homopolymer run length
                               allowed in the inner 30 bp of flanks or across the variant junction;
                               default == 8""",
                               default=8)
    kDesignShared.add_argument("--minDepth", dest="minDepth",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum per-base read depth across
                               marker flanks for BAM-checked samples; default == 5""",
                               default=5)
    kDesignShared.add_argument("--maxDepthMult", dest="maxDepthMult",
                               required=False,
                               type=float,
                               help="""Optionally, specify the maximum read depth as a multiple of
                               each BAM's chromosome mean depth to flag collapsed repeats (set to 0
                               to disable); default == 2.5""",
                               default=2.5)
    kDesignShared.add_argument("--minBamMAPQ", dest="minBamMAPQ",
                               required=False,
                               type=float,
                               help="""Optionally, specify the minimum mean read MAPQ across the
                               marker window for BAM-checked samples; default == 20.0""",
                               default=20.0)
    kDesignShared.add_argument("--maxClipFrac", dest="maxClipFrac",
                               required=False,
                               type=float,
                               help="""Optionally, specify the maximum fraction of reads
                               soft-clipped (>= 5 bp) within the marker window for BAM-checked
                               samples; default == 0.2""",
                               default=0.2)
    kDesignShared.add_argument("--maxAltFrac", dest="maxAltFrac",
                               required=False,
                               type=float,
                               help="""Optionally, specify the maximum fraction of reads supporting
                               an uncalled base or indel at unmasked positions in BAM-checked
                               samples; default == 0.1""",
                               default=0.1)
    kDesignShared.add_argument("--minMAPQ", dest="minMAPQ",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum minimap2 MAPQ required for
                               uniqueness verification against -f and --extraGenomes;
                               default == 20""",
                               default=20)
    kDesignShared.add_argument("--threads", dest="threads",
                               required=False,
                               type=int,
                               help="""Optionally, specify the number of threads to use with
                               minimap2 and samtools; default == 1""",
                               default=1)
    kDesignShared.add_argument("--minimap2", dest="minimap2",
                               required=False,
                               help="""Optionally, specify the location of the minimap2 executable
                               if it is not discoverable in your system PATH""",
                               default=None)
    kDesignShared.add_argument("--samtools", dest="samtools",
                               required=False,
                               help="""Optionally, specify the location of the samtools executable
                               if it is not discoverable in your system PATH (only required with
                               --bam)""",
                               default=None)
    
    # KASP > design mode
    kdesignparser = subKaspParsers.add_parser("design",
                                              parents=[p, kDesignShared],
                                              add_help=False,
                                              help="Design diagnostic KASP markers near target genomic positions")
    kdesignparser.set_defaults(func=kmain)
    
    kdesignparser.add_argument("-p", dest="positions",
                               required=True,
                               nargs="+",
                               help="""Specify one or more target genomic positions as 'chrom:pos'
                               strings and/or TSV/BED file(s) with 'chrom<TAB>pos[<TAB>name]'
                               (or 'chrom<TAB>start<TAB>end[<TAB>name]' for BED files)""")
    kdesignparser.add_argument("--numMarkers", dest="numMarkers",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum number of candidate markers
                               to design per target position; default == 3""",
                               default=3)
    kdesignparser.add_argument("--maxDist", dest="maxDist",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum distance (bp) from each
                               target position within which to search for candidate markers;
                               default == 50000""",
                               default=50000)
    kdesignparser.add_argument("--minSpacing", dest="minSpacing",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum spacing (bp) between
                               designed markers returned for the same target position;
                               default == 250""",
                               default=250)
    
    # KASP > autodesign mode
    kautodesignparser = subKaspParsers.add_parser("autodesign",
                                                  parents=[p, kDesignShared],
                                                  add_help=False,
                                                  help="Discover the best diagnostic KASP marker(s) per chromosome across a genome")
    kautodesignparser.set_defaults(func=kmain)
    
    kautodesignparser.add_argument("--chroms", dest="chroms",
                                   required=False,
                                   nargs="+",
                                   help="""Optionally, specify one or more chromosome/scaffold names
                                   from -f to scan; default is all chromosomes >= --minChromLen""",
                                   default=None)
    kautodesignparser.add_argument("--minChromLen", dest="minChromLen",
                                   required=False,
                                   type=int,
                                   help="""Optionally, skip chromosomes/scaffolds shorter than this
                                   length (bp); set to 0 to scan all sequences; default == 1000000""",
                                   default=1000000)
    kautodesignparser.add_argument("--numMarkers", dest="numMarkers",
                                   required=False,
                                   type=int,
                                   help="""Optionally, specify the number of best markers to output
                                   per chromosome; default == 1""",
                                   default=1)
    kautodesignparser.add_argument("--minSpacing", dest="minSpacing",
                                   required=False,
                                   type=int,
                                   help="""Optionally, specify the minimum spacing (bp) between
                                   designed markers returned on the same chromosome when
                                   --numMarkers > 1; default == 100000""",
                                   default=100000)
    kautodesignparser.add_argument("--shortlist", dest="shortlist",
                                   required=False,
                                   type=int,
                                   help="""Optionally, specify the maximum number of Stage-1
                                   VCF/FASTA candidates per chromosome passed to BAM and minimap2
                                   verification; default == 200""",
                                   default=200)
    
    # MSA subparser
    mparser = subparsers.add_parser("msa",
                                    parents=[p],
                                    add_help=False,
                                    help="MSA variant analysis")
    mparser.set_defaults(func=mmain)
    
    subMSAParsers = mparser.add_subparsers(dest="msaMode",
                                           required=True)
    
    # MSA > plot subparser
    mplotparser = subMSAParsers.add_parser("plot",
                                           parents=[p],
                                           add_help=False,
                                           help="Plot MSA file data")
    mplotparser.set_defaults(func=mmain)
    
    subMsaPlotParsers = mplotparser.add_subparsers(dest="msaPlotMode",
                                                   required=True)
    
    # MSA > plot > stats mode
    msaplotstatsparser = subMsaPlotParsers.add_parser("stats",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Plot MSA statistics")
    msaplotstatsparser.add_argument("-i", dest="msaFiles",
                                    required=True,
                                    nargs="+",
                                    help="""Specify the location(s) of MSA FASTA file(s) to plot
                                    and/or directories containing MSA files which end with
                                    any of the indicated --suffix values""")
    msaplotstatsparser.add_argument("-o", dest="outputFileName",
                                    required=True,
                                    help="Location to write output file")
    msaplotstatsparser.add_argument("-s", dest="statistic",
                                    required=True,
                                    choices=["gc", "mac", "maf", "gaprate", "uniqueness"],
                                    help="Specify which statistic to plot")
    msaplotstatsparser.add_argument("--metadata", dest="metadataGroups",
                                    required=False,
                                    help="""If you are choosing to produce '-s uniqueness'
                                    statistics, you must provide a headerless two-column tab-separated
                                    file with a unique prefix (left) followed by its group number
                                    (1 or 2; or 0 to exclude sample from calculation)""",
                                    default=None)
    msaplotstatsparser.add_argument("--suffix", dest="suffixes",
                                    required=False,
                                    nargs="+",
                                    help="""Optionally, specify one or more suffixes
                                    to identify MSA files in any directories
                                    specified with -i; default is '.fa .fasta .fna .faa .fas'""",
                                    default=[".fa", ".fasta", ".fna", ".faa", ".fas"])
    msaplotstatsparser.add_argument("--colour", dest="colourMap",
                                    required=False,
                                    choices=["viridis", "Greys", "GnBu", "RdBu"],
                                    help="""Optionally, specify the colour scheme to use for the plot;
                                    default is 'viridis'; refer to
                                    https://matplotlib.org/stable/users/explain/colors/colormaps.html
                                    for examples""",
                                    default="viridis")
    msaplotstatsparser.add_argument("--width", dest="width",
                                    type=int,
                                    required=False,
                                    help="""Optionally, specify the output plot width (default=10)""",
                                    default=10)
    msaplotstatsparser.add_argument("--height", dest="height",
                                    type=int,
                                    required=False,
                                    help="""Optionally, specify the output plot height (default=6)""",
                                    default=6)
    
    # MSA > plot > alignment mode
    msaplotalignparser = subMsaPlotParsers.add_parser("alignment",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Visualise alignment")
    msaplotalignparser.add_argument("-i", dest="msaFiles",
                                    required=True,
                                    nargs="+",
                                    help="""Specify the location(s) of MSA FASTA file(s) to plot
                                    and/or directories containing MSA files which end with
                                    any of the indicated --suffix values""")
    msaplotalignparser.add_argument("-o", dest="outputDirectory",
                                    required=True,
                                    help="Location to write output files")
    msaplotalignparser.add_argument("-s", dest="statistic",
                                    required=True,
                                    choices=["maf", "gaprate", "uniqueness"],
                                    help="Specify which statistic to plot")
    msaplotalignparser.add_argument("-f", dest="fileFormat",
                                    required=True,
                                    choices=["png", "pdf", "svg"],
                                    help="Specify what file type to produce")
    msaplotalignparser.add_argument("--metadata", dest="metadataGroups",
                                    required=False,
                                    help="""If you are choosing to produce '-s uniqueness'
                                    statistics, you must provide a headerless two-column tab-separated
                                    file with a unique prefix (left) followed by its group number
                                    (1 or 2; or 0 to exclude sample from calculation)""",
                                    default=None)
    msaplotalignparser.add_argument("--domtblout", dest="domtbloutFileName",
                                    required=False,
                                    help="""If you want to annotate domains atop the MSA visual,
                                    specify a HMMER3 domtblout file containing predictions for all
                                    sequences which might be located in any -i files.""",
                                    default=None)
    msaplotalignparser.add_argument("--annotarium", dest="annotariumDir",
                                    required=False,
                                    help="""If you specify --domtblout, you need to additionally indicate
                                    the location of the annotarium repository so variantopia can
                                    import necessary code""",
                                    default=None)
    msaplotalignparser.add_argument("--suffix", dest="suffixes",
                                    required=False,
                                    nargs="+",
                                    help="""Optionally, specify one or more suffixes
                                    to identify MSA files in any directories
                                    specified with -i; default is '.fa .fasta .fna .faa .fas'""",
                                    default=[".fa", ".fasta", ".fna", ".faa", ".fas"])
    msaplotalignparser.add_argument("--width", dest="width",
                                    type=int,
                                    required=False,
                                    help="""Optionally, specify the output plot width (default=10)""",
                                    default=10)
    msaplotalignparser.add_argument("--height", dest="height",
                                    type=int,
                                    required=False,
                                    help="""Optionally, specify the output plot height (default=6)""",
                                    default=6)
    msaplotalignparser.add_argument("--wrap", dest="wrapLength",
                                    type=int,
                                    required=False,
                                    help="""Optionally, specify the length of residues to display as a
                                    single line before wrapping occurs onto a subsequent
                                    line (default=60)""",
                                    default=60)
    
    # MSA > report subparser
    msareportparser = subMSAParsers.add_parser("report",
                                             parents=[p],
                                             add_help=False,
                                             help="Report MSA variants")
    
    msareportparser.set_defaults(func=mmain)
    
    subMsaReportParsers = msareportparser.add_subparsers(dest="msaReportMode",
                                                         required=True)
    
    # MSA > report > per_variant mode
    msareppv = subMsaReportParsers.add_parser("per_variant",
                                              parents=[p],
                                              add_help=False,
                                              help="Per-variant MSA report")
    msareppv.add_argument("-i", dest="msaFiles",
                          required=True,
                          nargs="+",
                          help="""Specify the location(s) of MSA FASTA file(s) to plot
                          and/or directories containing MSA files which end with
                          any of the indicated --suffix values""")
    msareppv.add_argument("-o", dest="outputFileName",
                          required=True,
                          help="Location to write output file")
    msareppv.add_argument("--suffix", dest="suffixes",
                          required=False,
                          nargs="+",
                          help="""Optionally, specify one or more suffixes
                          to identify MSA files in any directories
                          specified with -i; default is '.fa .fasta .fna .faa .fas'""",
                          default=[".fa", ".fasta", ".fna", ".faa", ".fas"])
    msareppv.add_argument("--reportUntilStop", dest="reportUntilStop",
                          required=False,
                          action="store_true",
                          help="""Optionally provide this argument if you do not want to see variants
                          reported for a sequence after a stop codon is encountered in that sequence
                          (variants will be reported in other sequences if they don't encounter that
                          stop codon)""",
                          default=False)
    
    # MSA > report > per_sequence mode
    msarepps = subMsaReportParsers.add_parser("per_sequence",
                                              parents=[p],
                                              add_help=False,
                                              help="Per-sequence MSA report")
    msarepps.add_argument("-i", dest="msaFiles",
                          required=True,
                          nargs="+",
                          help="""Specify the location(s) of MSA FASTA file(s) to plot
                          and/or directories containing MSA files which end with
                          any of the indicated --suffix values""")
    msarepps.add_argument("-o", dest="outputFileName",
                          required=True,
                          help="Location to write output file")
    msarepps.add_argument("--suffix", dest="suffixes",
                          required=False,
                          nargs="+",
                          help="""Optionally, specify one or more suffixes
                          to identify MSA files in any directories
                          specified with -i; default is '.fa .fasta .fna .faa .fas'""",
                          default=[".fa", ".fasta", ".fna", ".faa", ".fas"])
    msarepps.add_argument("--reportUntilStop", dest="reportUntilStop",
                          required=False,
                          action="store_true",
                          help="""Optionally provide this argument if you do not want to see variants
                          reported for a sequence after a stop codon is encountered in that sequence
                          (variants will be reported in other sequences if they don't encounter that
                          stop codon)""",
                          default=False)
    
    # Pangenome subparser
    panparser = subparsers.add_parser("pangenome",
                                      parents=[p],
                                      add_help=False,
                                      help="Pangenome result analysis")
    panparser.set_defaults(func=panmain)
    
    subPanParsers = panparser.add_subparsers(dest="panMode",
                                           required=True)
    
    # Pangenome > paint mode
    panpaintparser = subPanParsers.add_parser("paint",
                                              parents=[p],
                                              add_help=False,
                                              help="Infer parental haplotype blocks inherited by progeny")
    panpaintparser.set_defaults(func=panmain)
    
    panpaintparser.add_argument("-i", dest="vcfFile",
                                required=True,
                                help="""Location of VCF file containing pangenome parent haplotypes and
                                progeny genotypes""")
    panpaintparser.add_argument("-p", dest="parents",
                                required=True,
                                nargs=2,
                                help="Specify the two parent samples")
    panpaintparser.add_argument("-r", dest="reference",
                                required=True,
                                help="""Specify the parent sample that provided the pangenome reference; see
                                --refHap for which of its haplotypes this was""")
    panpaintparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="""Location to write output TSV file of haplotype blocks; phase switch
                                corrections are written alongside it to <prefix>.phase_segments.tsv""")
    panpaintparser.add_argument("--refHap", dest="referenceHaplotype",
                                required=False,
                                type=int,
                                help="""Optionally specify which haplotype of the -r parent was the pangenome
                                reference; its other haplotypes are assumed to occur in the VCF in sequential
                                order; default == 1""",
                                default=1)
    panpaintparser.add_argument("--rate", dest="recombinationRate",
                                required=False,
                                type=float,
                                help="""Optionally specify the expected recombination rate in cM/Mb;
                                default == 1.0""",
                                default=1.0)
    panpaintparser.add_argument("--error", dest="errorRate",
                                required=False,
                                type=float,
                                help="""Optionally specify the expected rate of progeny genotyping
                                errors; default == 0.02""",
                                default=0.02)
    panpaintparser.add_argument("--minGQ", dest="minGQ",
                                required=False,
                                type=int,
                                help="""Optionally specify the minimum GQ for a progeny genotype
                                to be used; default == 30""",
                                default=30)
    panpaintparser.add_argument("--maxSiteError", dest="maxSiteError",
                                required=False,
                                type=float,
                                help="""Optionally specify the maximum proportion of progeny at a site
                                whose genotypes cannot be inherited from the parents before the site
                                is ignored; default == 0.2""",
                                default=0.2)
    panpaintparser.add_argument("--minBlock", dest="minBlockSize",
                                required=False,
                                type=int,
                                help="""Optionally specify the minimum size (bp) of a haplotype block
                                flanked by crossovers on both sides, i.e., the minimum realistic distance
                                between two crossovers; shorter blocks are merged into their neighbours;
                                default == 1000000""",
                                default=1000000)
    panpaintparser.add_argument("--minMarkers", dest="minMarkers",
                                required=False,
                                type=int,
                                help="""Optionally specify the minimum net number of markers (supporting
                                minus conflicting) for a haplotype block; blocks with fewer are merged
                                into their neighbours; default == 50""",
                                default=50)
    panpaintparser.add_argument("--phaseShared", dest="phaseShared",
                                required=False,
                                type=float,
                                help="""Optionally specify the minimum proportion of offspring (and at
                                least 3) sharing a breakpoint for it to be treated as a phase switch error
                                in the parent's haplotypes and corrected; set to 0 to disable;
                                default == 0.75""",
                                default=0.75)
    
    # Pangenome > plot subparser
    panplotparser = subPanParsers.add_parser("plot",
                                             parents=[p],
                                             add_help=False,
                                             help="Plot pangenome haplotypes")
    panplotparser.set_defaults(func=panmain)
    
    subPanPlotParsers = panplotparser.add_subparsers(dest="panPlotMode",
                                                     required=True)
    
    # Pangenome > plot > paint mode
    panplotpaintparser = subPanPlotParsers.add_parser("paint",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Circos plot of progeny painted with inherited parental haplotypes")
    panplotpaintparser.add_argument("-i", dest="vcfFile",
                                    required=True,
                                    help="""Location of the VCF file given to 'pangenome paint' mode; its
                                    header provides chromosome lengths""")
    panplotpaintparser.add_argument("-t", dest="paintFile",
                                    required=True,
                                    help="Location of the TSV file produced by 'pangenome paint' mode")
    panplotpaintparser.add_argument("-o", dest="outputFileName",
                                    required=True,
                                    help="Location to write output file; must end in .pdf, .png, or .svg")
    panplotpaintparser.add_argument("--samples", dest="samples",
                                    required=False,
                                    nargs="+",
                                    help="""Optionally specify one or more progeny samples to plot, from
                                    outermost to innermost; default is all samples in file order""",
                                    default=[])
    panplotpaintparser.add_argument("--colours", dest="colours",
                                    required=False,
                                    nargs=4,
                                    help="""Optionally specify four colours for the first parent's haplotypes
                                    1 and 2, then the second parent's haplotypes 1 and 2; default is
                                    '#1f5fa8 #8ec1ee #c75a00 #fdbf80'""",
                                    default=["#1f5fa8", "#8ec1ee", "#c75a00", "#fdbf80"])
    panplotpaintparser.add_argument("--ticks", dest="tickInterval",
                                    required=False,
                                    type=int,
                                    help="""Optionally specify the interval (bp) between labelled chromosome
                                    ticks; default == 10000000""",
                                    default=10000000)
    panplotpaintparser.add_argument("--size", dest="figSize",
                                    required=False,
                                    type=float,
                                    help="""Optionally specify the width and height (inches) of the
                                    figure; default == 10""",
                                    default=10)
    panplotpaintparser.add_argument("--labelSize", dest="labelSize",
                                    required=False,
                                    type=float,
                                    help="""Optionally specify the font size of sample labels; default
                                    is scaled to the track height, up to a maximum of 8""",
                                    default=None)
    
    # Pangenome > plot > heterozygosity mode
    panplotheteroparser = subPanPlotParsers.add_parser("heterozygosity",
                                                       parents=[p],
                                                       add_help=False,
                                                       help="Progeny homozygosity and heterozygosity along chromosomes")
    panplotheteroparser.add_argument("-i", dest="vcfFile",
                                     required=True,
                                     help="Location of pangenome VCF file")
    panplotheteroparser.add_argument("-p", dest="parents",
                                     required=True,
                                     nargs=2,
                                     help="Specify the two parent samples; can be duplicate for selfing")
    panplotheteroparser.add_argument("-r", dest="reference",
                                     required=True,
                                     help="Specify the reference sample")
    panplotheteroparser.add_argument("-o", dest="outputFileName",
                                     required=True,
                                     help="Location to write output file")
    
    # Pangenome > plot > inheritance mode
    panplotinheritparser = subPanPlotParsers.add_parser("inheritance",
                                                        parents=[p],
                                                        add_help=False,
                                                        help="Inferences of progeny haplotype inheritance")
    panplotinheritparser.add_argument("-i", dest="vcfFile",
                                      required=True,
                                      help="Location of pangenome VCF file")
    panplotinheritparser.add_argument("-p", dest="parents",
                                      required=True,
                                      nargs=2,
                                      help="Specify the two parent samples; can be duplicate for selfing")
    panplotinheritparser.add_argument("-r", dest="reference",
                                      required=True,
                                      help="Specify the reference sample")
    panplotinheritparser.add_argument("-o", dest="outputFileName",
                                      required=True,
                                      help="Location to write output file")
    panplotinheritparser.add_argument("--refHap", dest="referenceHaplotype",
                                      required=False,
                                      type=int,
                                      help="""Optionally specify which haplotype of the -r parent was the pangenome
                                      reference; its other haplotypes are assumed to occur in the VCF in sequential
                                      order; default == 1""",
                                      default=1)

    # PLINK subparser
    plparser = subparsers.add_parser("plink",
                                     parents=[p],
                                     add_help=False,
                                     help="PLINK dataset handling")
    plparser.set_defaults(func=plmain)

    subPlinkParsers = plparser.add_subparsers(dest="plinkMode",
                                              required=True)

    # PLINK > filter mode
    plfilterparser = subPlinkParsers.add_parser("filter",
                                                parents=[p],
                                                add_help=False,
                                                help="Filter samples and variants of a dataset")
    plfilterparser.set_defaults(func=plmain)

    plfilterparser.add_argument("-i", dest="plinkPrefix",
                                required=True,
                                help="Prefix of PLINK files")
    plfilterparser.add_argument("-if", dest="inputFormat",
                                required=True,
                                choices=["pgen", "bgen", "bed"],
                                help="Specify the input PLINK file type")
    plfilterparser.add_argument("-o", dest="outputPrefix",
                                required=True,
                                help="Prefix to write the filtered PLINK files to")
    plfilterparser.add_argument("-of", dest="outputFormat",
                                required=True,
                                choices=["pgen", "bgen", "bed"],
                                help="Specify the output PLINK file type")
    plfilterparser.add_argument("--nonfounders", dest="nonfounders",
                                required=False,
                                action="store_true",
                                help="""Specify whether allele frequencies used for --maf filtering
                                should be calculated with all samples being treated as founders""",
                                default=False)
    plfilterparser.add_argument("--remove", dest="removeFile",
                                required=False,
                                help="""Optionally, provide a file listing samples to exclude
                                (one IID per line, or FID and IID columns)""",
                                default=None)
    plfilterparser.add_argument("--requirePheno", dest="requirePheno",
                                required=False,
                                action="store_true",
                                help="""Optionally, exclude samples with a missing phenotype""",
                                default=False)
    plfilterparser.add_argument("--snpsOnly", dest="snpsOnly",
                                required=False,
                                action="store_true",
                                help="""Optionally, retain only SNPs with A/C/G/T alleles""",
                                default=False)
    plfilterparser.add_argument("--geno", dest="geno",
                                required=False,
                                type=float,
                                help="""Optionally, specify the maximum variant missingness for
                                a variant to be retained; default == 0.1""",
                                default=0.1)
    plfilterparser.add_argument("--maf", dest="maf",
                                required=False,
                                type=float,
                                help="""Optionally, specify the minimum minor allele frequency for
                                a variant to be retained; default == 0.01""",
                                default=0.01)
    plfilterparser.add_argument("--threads", dest="threads",
                                required=False,
                                type=int,
                                help="""Optionally, specify the number of threads to use with
                                PLINK2 tasks; default == 1""",
                                default=1)
    plfilterparser.add_argument("--mem", dest="memory",
                                required=False,
                                help="""Optionally, specify the amount of memory to use with
                                PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                                '16000000Kb')""",
                                default="16Gb")
    plfilterparser.add_argument("--plink2", dest="plink2",
                                required=False,
                                help="""Optionally, specify the location of the plink2 executable
                                if it is not discoverable in your system PATH""",
                                default=None)

    # PLINK > king mode
    plkingparser = subPlinkParsers.add_parser("king",
                                              parents=[p],
                                              add_help=False,
                                              help="KING kinship and pedigree checks with a clustered heatmap")
    plkingparser.set_defaults(func=plmain)

    plkingparser.add_argument("-i", dest="plinkPrefix",
                              required=True,
                              help="Prefix of PLINK files")
    plkingparser.add_argument("-if", dest="inputFormat",
                              required=True,
                              choices=["pgen", "bgen", "bed"],
                              help="Specify the input PLINK file type")
    plkingparser.add_argument("-o", dest="outputDirectory",
                              required=True,
                              help="Location to write kinship results, pedigree checks and plots")
    plkingparser.add_argument("--extract", dest="extractFile",
                              required=False,
                              help="""Optionally, restrict kinship estimation to the variants in
                              a .pvar, .pvar.zst or .bim file (e.g., from 'plink prune') or a
                              list of variant IDs; recommended unless the input is LD pruned""",
                              default=None)
    plkingparser.add_argument("--minKinship", dest="minKinship",
                              required=False,
                              type=float,
                              help="""Optionally, specify the minimum kinship for a recorded
                              parent-offspring pair to pass; default == 0.177 (the lower bound
                              of the first-degree range)""",
                              default=0.177)
    plkingparser.add_argument("--title", dest="title",
                              required=False,
                              help="""Optionally, specify a title for the plot; default is
                              the base name of the input prefix""",
                              default=None)
    plkingparser.add_argument("--threads", dest="threads",
                              required=False,
                              type=int,
                              help="""Optionally, specify the number of threads to use with
                              PLINK2 tasks; default == 1""",
                              default=1)
    plkingparser.add_argument("--mem", dest="memory",
                              required=False,
                              help="""Optionally, specify the amount of memory to use with
                              PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                              '16000000Kb')""",
                              default="16Gb")
    plkingparser.add_argument("--plink2", dest="plink2",
                              required=False,
                              help="""Optionally, specify the location of the plink2 executable
                              if it is not discoverable in your system PATH""",
                              default=None)
    plkingparser.add_argument("--rscript", dest="rscript",
                              required=False,
                              help="""Optionally, specify the location of the Rscript executable
                              if it is not discoverable in your system PATH; R packages optparse,
                              data.table and ggplot2 are required""",
                              default=None)

    # PLINK > pca mode
    plpcaparser = subPlinkParsers.add_parser("pca",
                                             parents=[p],
                                             add_help=False,
                                             help="PCA of a (pruned) dataset with diagnostic plots")
    plpcaparser.set_defaults(func=plmain)

    plpcaparser.add_argument("-i", dest="plinkPrefix",
                             required=True,
                             help="Prefix of PLINK files")
    plpcaparser.add_argument("-if", dest="inputFormat",
                             required=True,
                             choices=["pgen", "bgen", "bed"],
                             help="Specify the input PLINK file type")
    plpcaparser.add_argument("-o", dest="outputDirectory",
                             required=True,
                             help="Location to write PCA results and plots")
    plpcaparser.add_argument("--nonfounders", dest="nonfounders",
                             required=False,
                             action="store_true",
                             help="""Specify whether allele frequencies used to standardise
                             genotypes should be calculated with all samples being treated
                             as founders""",
                             default=False)
    plpcaparser.add_argument("--npcs", dest="npcs",
                             required=False,
                             type=int,
                             help="""Optionally, specify the number of principal components
                             to compute; default == 20""",
                             default=20)
    plpcaparser.add_argument("--plotPCs", dest="plotPCs",
                             required=False,
                             type=int,
                             help="""Optionally, specify the number of principal components
                             to show in the PC pairs and loadings plots; default == 8""",
                             default=8)
    plpcaparser.add_argument("--title", dest="title",
                             required=False,
                             help="""Optionally, specify a title for the plots; default is
                             the base name of the input prefix""",
                             default=None)
    plpcaparser.add_argument("--threads", dest="threads",
                             required=False,
                             type=int,
                             help="""Optionally, specify the number of threads to use with
                             PLINK2 tasks; default == 1""",
                             default=1)
    plpcaparser.add_argument("--mem", dest="memory",
                             required=False,
                             help="""Optionally, specify the amount of memory to use with
                             PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                             '16000000Kb')""",
                             default="16Gb")
    plpcaparser.add_argument("--plink2", dest="plink2",
                             required=False,
                             help="""Optionally, specify the location of the plink2 executable
                             if it is not discoverable in your system PATH""",
                             default=None)
    plpcaparser.add_argument("--rscript", dest="rscript",
                             required=False,
                             help="""Optionally, specify the location of the Rscript executable
                             if it is not discoverable in your system PATH; R packages optparse,
                             data.table and ggplot2 are required""",
                             default=None)

    # PLINK > prune mode
    plpruneparser = subPlinkParsers.add_parser("prune",
                                               parents=[p],
                                               add_help=False,
                                               help="Prune a dataset of biparental famil(y/ies)")
    plpruneparser.set_defaults(func=plmain)

    plpruneparser.add_argument("-i", dest="plinkPrefix",
                               required=True,
                               help="Prefix of PLINK files")
    plpruneparser.add_argument("-if", dest="inputFormat",
                               required=True,
                               choices=["pgen", "bgen", "bed"],
                               help="Specify the input PLINK file type")
    plpruneparser.add_argument("-o", dest="outputPrefix",
                               required=True,
                               help="Prefix to write the pruned PLINK files to")
    plpruneparser.add_argument("-of", dest="outputFormat",
                               required=True,
                               choices=["pgen", "bgen", "bed"],
                               help="Specify the output PLINK file type")
    plpruneparser.add_argument("--nonfounders", dest="nonfounders",
                               required=False,
                               action="store_true",
                               help="""Specify whether LD should be calculated with
                               all samples being treated as founders; this also applies to
                               allele frequencies used for --maf filtering""",
                               default=False)
    plpruneparser.add_argument("--remove", dest="removeFile",
                               required=False,
                               help="""Optionally, provide a file listing samples to exclude
                               (one IID per line, or FID and IID columns)""",
                               default=None)
    plpruneparser.add_argument("--requirePheno", dest="requirePheno",
                               required=False,
                               action="store_true",
                               help="""Optionally, exclude samples with a missing phenotype""",
                               default=False)
    plpruneparser.add_argument("--geno", dest="geno",
                               required=False,
                               type=float,
                               help="""Optionally, specify the maximum variant missingness for
                               a SNP to be considered for pruning; default == 0.05""",
                               default=0.05)
    plpruneparser.add_argument("--maf", dest="maf",
                               required=False,
                               type=float,
                               help="""Optionally, specify the minimum minor allele frequency for
                               a SNP to be considered for pruning; default == 0.05""",
                               default=0.05)
    plpruneparser.add_argument("--r2", dest="r2",
                               required=False,
                               type=float,
                               help="""Optionally, specify the r^2 threshold for both pruning
                               stages; default == 0.2""",
                               default=0.2)
    plpruneparser.add_argument("--windowKb", dest="windowKb",
                               required=False,
                               type=int,
                               help="""Optionally, specify the window size (kb) for the second,
                               wide-window pruning stage, or 0 to skip it; default == 1000""",
                               default=1000)
    plpruneparser.add_argument("--densityCap", dest="densityCap",
                               required=False,
                               type=float,
                               help="""Optionally, cap the number of pruned SNPs in each 1 Mb bin
                               at this multiple of the genome-wide median bin count (e.g., 3);
                               default is to not apply a density cap""",
                               default=None)
    plpruneparser.add_argument("--threads", dest="threads",
                               required=False,
                               type=int,
                               help="""Optionally, specify the number of threads to use with
                               PLINK2 tasks; default == 1""",
                               default=1)
    plpruneparser.add_argument("--mem", dest="memory",
                               required=False,
                               help="""Optionally, specify the amount of memory to use with
                               PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                               '16000000Kb')""",
                               default="16Gb")
    plpruneparser.add_argument("--tmpDir", dest="tmpDir",
                               required=False,
                               help="""Optionally, specify the directory in which to create the
                               temporary working directory; default is the output directory""",
                               default=None)
    plpruneparser.add_argument("--keepTmp", dest="keepTmp",
                               required=False,
                               action="store_true",
                               help="""Optionally, keep the temporary working directory and its
                               intermediate files rather than deleting them""",
                               default=False)
    plpruneparser.add_argument("--plink2", dest="plink2",
                               required=False,
                               help="""Optionally, specify the location of the plink2 executable
                               if it is not discoverable in your system PATH""",
                               default=None)

    # PLINK > QC mode
    plqcparser = subPlinkParsers.add_parser("qc",
                                            parents=[p],
                                            add_help=False,
                                            help="Generate QC statistics for a PLINK dataset")
    plqcparser.set_defaults(func=plmain)

    plqcparser.add_argument("-i", dest="plinkPrefix",
                            required=True,
                            help="Prefix of PLINK files")
    plqcparser.add_argument("-if", dest="inputFormat",
                            required=True,
                            choices=["pgen", "bgen", "bed"],
                            help="Specify the input PLINK file type")
    plqcparser.add_argument("-o", dest="outputDirectory",
                            required=True,
                            help="Location to write output QC files")
    plqcparser.add_argument("--threads", dest="threads",
                            required=False,
                            type=int,
                            help="""Optionally, specify the number of threads to use with
                            PLINK2 tasks; default == 1""",
                            default=1)
    plqcparser.add_argument("--mem", dest="memory",
                            required=False,
                            help="""Optionally, specify the amount of memory to use with
                            PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                            '16000000Kb')""",
                            default="16Gb")
    plqcparser.add_argument("--plink2", dest="plink2",
                            required=False,
                            help="""Optionally, specify the location of the plink2 executable
                            if it is not discoverable in your system PATH""",
                            default=None)

    # SAIGE subparser
    saparser = subparsers.add_parser("saige",
                                     parents=[p],
                                     add_help=False,
                                     help="SAIGE association testing")
    saparser.set_defaults(func=samain)

    subSaigeParsers = saparser.add_subparsers(dest="saigeMode",
                                              required=True)

    # Arguments shared by SAIGE modes
    saShared = argparse.ArgumentParser(add_help=False)
    saShared.add_argument("-e", dest="eigenvecFile",
                          required=True,
                          help="PLINK2 .eigenvec file of the PCA (e.g., from 'plink pca')")
    saShared.add_argument("--phenoColumn", dest="phenoColumn",
                          required=False,
                          help="""Optionally, specify the sample information column holding the
                          phenotype; default is the first phenotype column (e.g., PHENO1)""",
                          default=None)
    saShared.add_argument("--traitType", dest="traitType",
                          required=False,
                          choices=["binary", "quantitative"],
                          help="""Optionally, specify the type of the phenotype: 'binary' (PLINK
                          coding of 1 = control, 2 = case, with 0 or -9 as missing), tested with
                          a logistic mixed model, or 'quantitative' (numbers, with -9 as
                          missing), tested with a linear mixed model; default == 'binary'""",
                          default="binary")
    saShared.add_argument("--noInvNormalize", dest="noInvNormalize",
                          required=False,
                          action="store_true",
                          help="""Optionally, provide this flag to fit a quantitative trait as it
                          is, rather than after an inverse normal transformation (the default
                          for --traitType quantitative)""",
                          default=False)
    saShared.add_argument("--relCutoff", dest="relCutoff",
                          required=False,
                          type=float,
                          help="""Optionally, specify the relatedness below which sparse GRM
                          entries are set to 0; default == 0.125""",
                          default=0.125)
    saShared.add_argument("--grmMarkers", dest="grmMarkers",
                          required=False,
                          type=int,
                          help="""Optionally, specify the number of randomly selected markers
                          used for the sparse GRM (capped at the number of variants in the
                          GRM fileset); default == 20000""",
                          default=20000)
    saShared.add_argument("--minMAF", dest="minMAF",
                          required=False,
                          type=float,
                          help="""Optionally, specify the minimum minor allele frequency of
                          variants to test; default == 0.01""",
                          default=0.01)
    saShared.add_argument("--minMAC", dest="minMAC",
                          required=False,
                          type=float,
                          help="""Optionally, specify the minimum minor allele count of
                          variants to test; default == 20 (matching the markers used to
                          estimate the variance ratio)""",
                          default=20)
    saShared.add_argument("--threads", dest="threads",
                          required=False,
                          type=int,
                          help="""Optionally, specify the number of threads to use with
                          PLINK2 tasks, the sparse GRM, and null model fitting; default == 1""",
                          default=1)
    saShared.add_argument("--jobs", dest="jobs",
                          required=False,
                          type=int,
                          help="""Optionally, specify the number of chromosomes to test in
                          parallel; each job needs its own memory (~2.5 GB for ~250 samples);
                          default == 1""",
                          default=1)
    saShared.add_argument("--mem", dest="memory",
                          required=False,
                          help="""Optionally, specify the amount of memory to use with
                          PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                          '16000000Kb')""",
                          default="16Gb")
    saShared.add_argument("--tmpDir", dest="tmpDir",
                          required=False,
                          help="""Optionally, specify the directory in which to create the
                          temporary working directory; default is the output directory""",
                          default=None)
    saShared.add_argument("--keepTmp", dest="keepTmp",
                          required=False,
                          action="store_true",
                          help="""Optionally, keep the temporary working directory and its
                          intermediate files rather than deleting them""",
                          default=False)
    saShared.add_argument("--plink2", dest="plink2",
                          required=False,
                          help="""Optionally, specify the location of the plink2 executable
                          if it is not discoverable in your system PATH""",
                          default=None)
    saShared.add_argument("--saigeDir", dest="saigeDir",
                          required=False,
                          help="""Optionally, specify a SAIGE source directory to run its
                          extdata scripts from; default is variantopia's external/SAIGE
                          submodule, then $SAIGEDIR""",
                          default=None)
    saShared.add_argument("--saigeRscript", dest="saigeRscript",
                          required=False,
                          help="""Optionally, specify the location of an Rscript executable
                          with the SAIGE R package installed (matching the --saigeDir
                          version); default is the pixi environment within --saigeDir, then
                          Rscript in your system PATH""",
                          default=None)

    # SAIGE > calibrate mode
    sacalibparser = subSaigeParsers.add_parser("calibrate",
                                               parents=[p, saShared],
                                               add_help=False,
                                               help="Calibrate the number of PC covariates by lambda GC")
    sacalibparser.set_defaults(func=samain)

    sacalibparser.add_argument("-i", dest="plinkPrefix",
                               required=True,
                               help="""Prefix of LD-pruned PLINK files (e.g., from 'plink prune'),
                               used for both the GRM and as the variants to test""")
    sacalibparser.add_argument("-if", dest="inputFormat",
                               required=True,
                               choices=["pgen", "bgen", "bed"],
                               help="Specify the input PLINK file type")
    sacalibparser.add_argument("-o", dest="outputDirectory",
                               required=True,
                               help="Location to write the calibration table, plot and logs")
    sacalibparser.add_argument("--pcSets", dest="pcSets",
                               required=True,
                               nargs="+",
                               help="""Specify the candidate PC covariate sets; an integer N means
                               the first N PCs (0 for none), and a comma-separated list means
                               those PCs (e.g., '0 1 2 3 5 1,2,4', or '3,' for PC3 alone)""")
    sacalibparser.add_argument("--title", dest="title",
                               required=False,
                               help="""Optionally, specify a title for the plot; default is
                               the base name of the input prefix""",
                               default=None)
    sacalibparser.add_argument("--rscript", dest="rscript",
                               required=False,
                               help="""Optionally, specify the location of the Rscript executable
                               used for plotting if it is not discoverable in your system PATH;
                               R packages optparse, data.table and ggplot2 are required""",
                               default=None)

    # SAIGE > gwas mode
    sagwasparser = subSaigeParsers.add_parser("gwas",
                                              parents=[p, saShared],
                                              add_help=False,
                                              help="Single-variant GWAS of a binary or quantitative trait")
    sagwasparser.set_defaults(func=samain)

    sagwasparser.add_argument("-i", dest="plinkPrefix",
                              required=True,
                              help="""Prefix of PLINK files of the variants to test (e.g., from
                              'plink filter'); the phenotype is taken from its sample information""")
    sagwasparser.add_argument("-if", dest="inputFormat",
                              required=True,
                              choices=["pgen", "bgen", "bed"],
                              help="Specify the input PLINK file type")
    sagwasparser.add_argument("-g", dest="grmPrefix",
                              required=True,
                              help="""Prefix of LD-pruned PLINK files (e.g., from 'plink prune')
                              used for the GRM""")
    sagwasparser.add_argument("-gf", dest="grmFormat",
                              required=True,
                              choices=["pgen", "bgen", "bed"],
                              help="Specify the GRM PLINK file type")
    sagwasparser.add_argument("-o", dest="outputDirectory",
                              required=True,
                              help="Location to write the null model and association results")
    sagwaspcs = sagwasparser.add_mutually_exclusive_group(required=True)
    sagwaspcs.add_argument("--npcs", dest="npcs",
                           type=int,
                           help="Specify the number of leading PCs to use as covariates (0 for none)",
                           default=None)
    sagwaspcs.add_argument("--pcs", dest="pcs",
                           help="Alternatively, specify a comma-separated list of PCs to use (e.g., 1,2,4)",
                           default=None)
    sagwaspcs.add_argument("--calibration", dest="calibrationFile",
                           help="""Alternatively, specify a .pc_calibration.tsv file (from
                           'saige calibrate') to use its suggested PC set""",
                           default=None)
    sagwasparser.add_argument("--covarSNPs", dest="covarSNPs",
                              required=False,
                              help="""Optionally, specify a comma-separated list of variant IDs
                              whose ALT allele dosages are added as covariates (e.g., to
                              condition on lead variants); missing dosages are mean-imputed""",
                              default=None)

    # SAIGE > summarise mode
    ## Options default to None so that values recorded by an earlier summary of
    ## the same run can be re-used; the effective defaults are noted in the help
    sasumparser = subSaigeParsers.add_parser("summarise",
                                             parents=[p],
                                             add_help=False,
                                             help="Plot, clump, inspect and annotate the results of 'saige gwas'")
    sasumparser.set_defaults(func=samain)

    sasumparser.add_argument("-i", dest="gwasDir",
                             required=True,
                             help="""Output directory of a 'saige gwas' run; its recorded inputs are
                             re-used, and results are written to its 'summarise' subdirectory.
                             Re-running skips steps whose settings and variantopia version are
                             unchanged, and re-uses settings from the earlier summary that are
                             not given again""")
    sasumparser.add_argument("--title", dest="title",
                             required=False,
                             help="""Optionally, specify a title for the plots; default is the
                             base name of the results and their covariates""",
                             default=None)
    sasumparser.add_argument("--suggestive", dest="suggestive",
                             required=False,
                             type=float,
                             help="""Optionally, specify the suggestive P threshold used for plots,
                             associated regions and clump index variants; default == 1e-5""",
                             default=None)
    sasumparser.add_argument("--regionGap", dest="regionGap",
                             required=False,
                             type=int,
                             help="""Optionally, specify the maximum gap (bp) between suggestive
                             variants merged into one associated region; default == 2000000""",
                             default=None)
    sasumparser.add_argument("--topN", dest="topN",
                             required=False,
                             type=int,
                             help="""Optionally, specify the number of top variants to list;
                             default == 50""",
                             default=None)
    sasumparser.add_argument("--clumpP2", dest="clumpP2",
                             required=False,
                             type=float,
                             help="""Optionally, specify the P threshold for variants to join a
                             clump; default == 0.01""",
                             default=None)
    sasumparser.add_argument("--clumpR2", dest="clumpR2",
                             required=False,
                             type=float,
                             help="""Optionally, specify the r^2 with an index variant needed to
                             join its clump; default == 0.2""",
                             default=None)
    sasumparser.add_argument("--clumpKb", dest="clumpKb",
                             required=False,
                             type=int,
                             help="""Optionally, specify the distance (kb) from an index variant
                             within which variants can join its clump; default == 2000""",
                             default=None)
    sasumparser.add_argument("--supportKb", dest="supportKb",
                             required=False,
                             type=int,
                             help="""Optionally, specify the distance (kb) either side of a lead
                             variant within which tested and suggestive variants are counted as
                             its local support; default == 250""",
                             default=None)
    sasumparser.add_argument("--linkR2", dest="linkR2",
                             required=False,
                             help="""Optionally, specify the r^2 with a stronger lead variant on another
                             chromosome at which a lead variant is flagged as linked to it; 'auto' instead flags a
                             lead whose strongest r^2 has an empirical P < 0.05
                             (Bonferroni-adjusted for the leads compared) against the r^2 between LD-pruned
                             variants on different chromosomes; default == 'auto'""",
                             default=None)
    sasumparser.add_argument("--gff3", dest="gff3File",
                             required=False,
                             help="""Optionally, specify a GFF3 of gene models to list the genes near
                             the lead variants of regions and clumps""",
                             default=None)
    sasumparser.add_argument("--annotable", dest="annotableFile",
                             required=False,
                             help="""Optionally, specify an annotable (format defined by annotarium) of
                             best BLAST hits per transcript to name the genes listed with --gff3""",
                             default=None)
    sasumparser.add_argument("--chromMap", dest="chromMap",
                             required=False,
                             help="""Optionally, provide a two-column TSV file relating --gff3 seqids
                             (left) to the GWAS chromosomes (right), as for 'vcf to plink
                             --chromMap'; default is that they are the same""",
                             default=None)
    sasumparser.add_argument("--radius", dest="radius",
                             required=False,
                             type=int,
                             help="""Optionally, specify the distance (bp) either side of a lead
                             variant within which genes are listed; default == 50000""",
                             default=None)
    sasumparser.add_argument("--annotateP", dest="annotateP",
                             required=False,
                             type=float,
                             help="""Optionally, only list genes near lead variants with P below
                             this; default is all lead variants""",
                             default=None)
    sasumparser.add_argument("--annotarium", dest="annotariumDir",
                             required=False,
                             help="""If you specify --gff3, you MUST indicate the location of the
                             annotarium repository so variantopia can import necessary code""",
                             default=None)
    sasumparser.add_argument("--threads", dest="threads",
                             required=False,
                             type=int,
                             help="""Optionally, specify the number of threads to use with
                             PLINK2 clumping and lead variant inspection; default == 1""",
                             default=1)
    sasumparser.add_argument("--mem", dest="memory",
                             required=False,
                             help="""Optionally, specify the amount of memory to use with
                             PLINK2 clumping and lead variant inspection; default == '16Gb'
                             (equivalent to '16000Mb' or
                             '16000000Kb')""",
                             default="16Gb")
    sasumparser.add_argument("--tmpDir", dest="tmpDir",
                             required=False,
                             help="""Optionally, specify the directory in which to create the
                             temporary working directory; default is the output directory""",
                             default=None)
    sasumparser.add_argument("--keepTmp", dest="keepTmp",
                             required=False,
                             action="store_true",
                             help="""Optionally, keep the temporary working directory and its
                             intermediate files rather than deleting them""",
                             default=False)
    sasumparser.add_argument("--plink2", dest="plink2",
                             required=False,
                             help="""Optionally, specify the location of the plink2 executable
                             if it is not discoverable in your system PATH""",
                             default=None)
    sasumparser.add_argument("--rscript", dest="rscript",
                             required=False,
                             help="""Optionally, specify the location of the Rscript executable
                             used for plotting if it is not discoverable in your system PATH;
                             R packages optparse, data.table and ggplot2 are required""",
                             default=None)

    # VCF subparser
    vparser = subparsers.add_parser("vcf",
                                    parents=[p],
                                    add_help=False,
                                    help="VCF handling")
    vparser.set_defaults(func=vmain)
    
    subVcfParsers = vparser.add_subparsers(dest="vcfMode",
                                           required=True)
    
    # VCF > copynum subparser
    vcnparser = subVcfParsers.add_parser("copynum",
                                         parents=[p],
                                         add_help=False,
                                         help="Copy number analysis")
    vcnparser.set_defaults(func=vmain)
    
    subVcfCopynumParsers = vcnparser.add_subparsers(dest="vcfCnMode",
                                                    required=True)
    
    # VCF > copynum > plot mode
    vcnplotparser = subVcfCopynumParsers.add_parser("plot",
                                                   parents=[p],
                                                   add_help=False,
                                                   help="Plot copy number inferences")
    vcnplotparser.add_argument("-i", dest="vcfFile",
                               required=True,
                               help="Location of VCF file to plot copy numbers for")
    vcnplotparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write output file; must end in .html")
    vcnplotparser.add_argument("--window", dest="windowSize",
                               required=False,
                               type=int,
                               help="""Optionally specify a window size within which to obtain
                               a median copy number value to smooth the data; default==10000
                               but set this to 0 or 1 to turn off window smoothing""",
                               default=10000)
    
    # VCF > panel mode
    vpanelparser = subVcfParsers.add_parser("panel",
                                            parents=[p],
                                            add_help=False,
                                            help="Produce a panel of variants from VCF data")
    vpanelparser.set_defaults(func=vmain)
    
    vpanelparser.add_argument("-i", dest="vcfFile",
                              required=True,
                              help="Location of VCF file containing variants to panel")
    vpanelparser.add_argument("-f", dest="fastaFile",
                              required=True,
                              help="Location of reference genome FASTA file")
    vpanelparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="""Location to write the subset VCF file""")
    vpanelparser.add_argument("-n", dest="numVariants",
                              required=True,
                              type=int,
                              help="Specify the number of variants to aim for in the output panel.")
    vpanelparser.add_argument("--threads", dest="threads",
                              required=False,
                              type=int,
                              help="""Optionally, specify the number of threads to use with parallelisable
                              tasks; default == 1""",
                              default=1)
    vpanelparser.add_argument("--vtypes", dest="variantTypes",
                              required=False,
                              nargs="+",
                              choices=["snp", "mnp", "indel"],
                              help="""Optionally specify one or more types of variants to allow for the panel;
                              by default all variant types are allowed i.e., '--vtypes snp mnp indel'""",
                              default=["snp", "mnp", "indel"])
    vpanelparser.add_argument("--biallelic", dest="biallelicOnly",
                              required=False,
                              action="store_true",
                              help="""Optionally, specify this flag to limit variants to biallelic calls and remove
                              multiallelic calls from consideration""",
                              default=False)
    
    # VCF > plot mode
    vplotparser = subVcfParsers.add_parser("plot",
                                           parents=[p],
                                           add_help=False,
                                           help="Plot VCF data")
    vplotparser.set_defaults(func=vmain)
    
    vplotparser.add_argument("-i", dest="vcfFile",
                             required=True,
                             help="Location of VCF file to plot")
    vplotparser.add_argument("-o", dest="outputFileName",
                             required=True,
                             help="""Location to write plot output; file extension
                             must be one of .png, .pdf, or .svg""")
    vplotparser.add_argument("-s", dest="statistic",
                             required=True,
                             choices=["snpnumber", "mac", "maf", "callrate", "het"],
                             help="Specify which statistic to plot")
    vplotparser.add_argument("-f", dest="feature",
                             required=True,
                             choices=["genes", "chromosomes"],
                             help="""Specify which type of feature to plot""")
    vplotparser.add_argument("-w", dest="windowSize",
                             required=True,
                             type=int,
                             help="""Specify the window size for statistics summarisation;
                             a size of 1 will plot the statistic for each nucleotide position
                             individually, while larger sizes will aggregate the statistic
                             over that many basepairs in length.""")
    vplotparser.add_argument("--aggregate", dest="aggregateApproach",
                             required=False,
                             choices=["default", "median", "mean", "minimum", "maximum", "sum"],
                             help="""Optionally, specify how to aggregate statistical values
                             within each window; default is 'default' which means the
                             aggregation approach will be selected automatically based on the
                             '-s' statistic; only relevant if window size (-w) > 1""",
                             default="default")
    vplotparser.add_argument("--ids", dest="idsToPlot",
                             required=False,
                             nargs="+",
                             help="""Optionally, specify the IDs of genes or chromosomes
                             to limit plotting to; alternatively, you may specify file
                             name(s) which list these IDs, one per line.""",
                             default=None)
    vplotparser.add_argument("--genome", dest="genomeFile",
                             required=False,
                             help="Specify genome file if '-f chromosomes' is used",
                             default=None)
    vplotparser.add_argument("--gff3", dest="gff3File",
                             required=False,
                             help="""Specify GFF3 file if '-f genes' is used, or if
                             you want gene locations to be annotated on a
                             '-f chromosomes' plot""",
                             default=None)
    vplotparser.add_argument("--colour", dest="colourMap",
                             required=False,
                             choices=["viridis", "Greys", "GnBu", "RdBu"],
                             help="""Optionally, specify the colour scheme to use for the plot;
                             default is 'viridis'; refer to
                             https://matplotlib.org/stable/users/explain/colors/colormaps.html
                             for examples""",
                             default="viridis")
    vplotparser.add_argument("--width", dest="width",
                             type=int,
                             required=False,
                             help="""Optionally, specify the output plot width (default=10)""",
                             default=10)
    vplotparser.add_argument("--height", dest="height",
                             type=int,
                             required=False,
                             help="""Optionally, specify the output plot height (default=6)""",
                             default=6)
    vplotparser.add_argument("--annotarium", dest="annotariumDir",
                             required=False,
                             help="""If you specify --gff3, you MUST indicate the location of the
                             annotarium repository so variantopia can import necessary code""",
                             default=None)
    
    # VCF > relabel mode
    vrelabelparser = subVcfParsers.add_parser("relabel",
                                              parents=[p],
                                              add_help=False,
                                              help="Update the samples and/or chromosome names of a VCF file")
    vrelabelparser.set_defaults(func=vmain)
    vrelabelparser.add_argument("-i", dest="vcfFile",
                                required=True,
                                help="Location of VCF file")
    vrelabelparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="Location to write relabel VCF output")
    vrelabelparser.add_argument("--sampleMap", dest="sampleMap",
                                required=False,
                                help="Location of ID mapping file with old:new identifier pairs for SAMPLES",
                                default=None)
    vrelabelparser.add_argument("--chromMap", dest="chromMap",
                                required=False,
                                help="Location of ID mapping file with old:new identifier pairs for CHROMOSOMES",
                                default=None)
    vrelabelparser.add_argument("--relaxSamples", dest="allowNoSampleMatch",
                                required=False,
                                action="store_true",
                                help="""Optionally provide this flag if you want to allow samples in the VCF
                                header to have no match in the ID mapping file; in practice this lets you rename
                                just a subset of samples rather than enforcing complete replacement""",
                                default=False)
    vrelabelparser.add_argument("--relaxChromosomes", dest="allowNoChromosomeMatch",
                                required=False,
                                action="store_true",
                                help="""Optionally provide this flag if you want to allow chromosomes in the VCF
                                to have no match in the ID mapping file; in practice this lets you rename
                                just a subset of chromosomes rather than enforcing complete replacement""",
                                default=False)
    
    # VCF > stats mode
    vstatsparser = subVcfParsers.add_parser("stats",
                                            parents=[p],
                                            add_help=False,
                                            help="Generate statistics for a VCF file")
    vstatsparser.set_defaults(func=vmain)
    vstatsparser.add_argument("-i", dest="vcfFile",
                              required=True,
                              help="Location of VCF file")
    vstatsparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Location to write statistics output")
    vstatsparser.add_argument("--threads", dest="threads",
                              required=False,
                              type=int,
                              help="""Optionally, specify the number of threads to use with parallelisable
                              tasks; default == 1""",
                              default=1)
    
    # VCF > filter mode
    vfilterparser = subVcfParsers.add_parser("filter",
                                             parents=[p],
                                             add_help=False,
                                             help="Filter VCF data")
    vfilterparser.set_defaults(func=vmain)
    vfilterparser.add_argument("-i", dest="vcfFile",
                               required=True,
                               help="Location of VCF file")
    vfilterparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write filtered VCF output")
    vfilterparser.add_argument("--gff3", dest="gff3File",
                               required=False,
                               help="""Optionally specify the location of a GFF3 file to filter
                               variants down to those which overlap with the indicated
                               --feature type""")
    vfilterparser.add_argument("--feature", dest="featureType",
                               required=False,
                               help="""If you specify --gff3, you may optionally indicate which feature
                               type in the GFF3 should be used for overlap filtration (default='gene')""",
                               default="gene")
    vfilterparser.add_argument("--annotarium", dest="annotariumDir",
                               required=False,
                               help="""If you specify --gff3, you MUST indicate the location of the
                               annotarium repository so variantopia can import necessary code""",
                               default=None)
    
    # VCF > haplotype mode
    vhapparser = subVcfParsers.add_parser("haplotype",
                                          parents=[p],
                                          add_help=False,
                                          help="Haplotype analysis")
    vhapparser.set_defaults(func=vmain)
    
    # VCF > to subparser
    vtoparser = subVcfParsers.add_parser("to",
                                         parents=[p],
                                         add_help=False,
                                         help="Reformat VCF data")
    vtoparser.set_defaults(func=vmain)
    
    subVcfToParsers = vtoparser.add_subparsers(dest="vcfToMode",
                                               required=True)
    
    # VCF > to > cf mode
    vtocparser = subVcfToParsers.add_parser("cf",
                                            parents=[p],
                                            add_help=False,
                                            help="Convert to CF format e.g., for IQ-TREE2")
    vtocparser.add_argument("-i", dest="vcfFile",
                            required=True,
                            help="Location of VCF file to reformat")
    vtocparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write reformatted file")
    vtocparser.add_argument("--genomeFile", dest="genomeFile",
                            required=False,
                            help="Specify genome file unless --snps is used",
                            default=None)
    vtocparser.add_argument("--snps", dest="onlySNPs",
                            required=False,
                            action="store_true",
                            help="Optionally, produce a .cf with only SNPs present",
                            default=False)
    
    # VCF > to > geno mode
    vtogparser = subVcfToParsers.add_parser("geno",
                                            parents=[p],
                                            add_help=False,
                                            help="Convert to geno format e.g., for ngsLD")
    vtogparser.add_argument("-i", dest="vcfFile",
                            required=True,
                            help="Location of VCF file to reformat")
    vtogparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write reformatted file")
    vtogparser.add_argument("--uncalled", dest="uncalledCharacter",
                            required=False,
                            help="""Optionally, set the character to use for uncalled
                            genotypes. Default is -1.""",
                            default="-1")
    vtogparser.add_argument("--keepM", dest="keepMultiallelic",
                            required=False,
                            action="store_true",
                            help="Optionally, keep multiallelic sites in the output file",
                            default=False)
    vtogparser.add_argument("--keepI", dest="keepIndels",
                            required=False,
                            action="store_true",
                            help="Optionally, keep indels in the output file",
                            default=False)
    
    # VCF > to > msa mode
    vtomparser = subVcfToParsers.add_parser("msa",
                                            parents=[p],
                                            add_help=False,
                                            help="Convert to MSA format of just variants e.g., for tree building")
    vtomparser.add_argument("-i", dest="vcfFile",
                            required=True,
                            help="Location of VCF file to reformat")
    vtomparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write reformatted file")
    vtomparser.add_argument("--ploidy", dest="ploidy",
                            required=False,
                            type=int,
                            help="Optionally, indicate the ploidy of the samples (default: 2)",
                            default=2)
    
    # VCF > to > plink mode
    vtoplparser = subVcfToParsers.add_parser("plink",
                                             parents=[p],
                                             add_help=False,
                                             help="Convert to PLINK2 format for subsequent analyses")
    vtoplparser.add_argument("-i", dest="vcfFile",
                             required=True,
                             help="Location of VCF file to reformat")
    vtoplparser.add_argument("-f", dest="famFile",
                             required=True,
                             help="""Location of .fam file describing each sample's family, parents,
                             sex and phenotype, matched to VCF samples by IID""")
    vtoplparser.add_argument("-o", dest="outputPrefix",
                             required=True,
                             help="Prefix to write the PLINK fileset to")
    vtoplparser.add_argument("-of", dest="outputFormat",
                             required=True,
                             choices=["pgen", "bgen", "bed"],
                             help="Specify the output PLINK file type")
    vtoplparser.add_argument("--chromMap", dest="chromMap",
                             required=False,
                             help="""Optionally, provide a two-column TSV file relating
                             VCF contigs (left) to simple PLINK-compliant chromosome numbers
                             (right). Unlisted contigs are removed from the resulting outputs""",
                             default=None)
    vtoplparser.add_argument("--sampleMap", dest="sampleMap",
                             required=False,
                             help="""Optionally, provide a two-column TSV file relating
                             VCF samples (left) to their sample IID listed in the .fam file
                             (right). Unlisted samples are removed from the resulting outputs""",
                             default=None)
    vtoplparser.add_argument("--threads", dest="threads",
                             required=False,
                             type=int,
                             help="""Optionally, specify the number of threads to use with
                             PLINK2 tasks; default == 1""",
                             default=1)
    vtoplparser.add_argument("--mem", dest="memory",
                             required=False,
                             help="""Optionally, specify the amount of memory to use with
                             PLINK2 tasks; default == '16Gb' (equivalent to '16000Mb' or
                             '16000000Kb')""",
                             default="16Gb")
    vtoplparser.add_argument("--maxAlleles", dest="maxAlleles",
                             required=False,
                             type=int,
                             help="""Optionally, specify the maximum number of alleles (REF + ALTs)
                             for a variant to be retained, or 0 for no limit; default == 2
                             (biallelic variants only)""",
                             default=2)
    vtoplparser.add_argument("--allowMissing", dest="allowMissing",
                             required=False,
                             action="store_true",
                             help="""Optionally, keep samples absent from the .fam file as
                             unphenotyped samples rather than raising an error""",
                             default=False)
    vtoplparser.add_argument("--tmpDir", dest="tmpDir",
                             required=False,
                             help="""Optionally, specify the directory in which to create the
                             temporary working directory; default is the output directory""",
                             default=None)
    vtoplparser.add_argument("--keepTmp", dest="keepTmp",
                             required=False,
                             action="store_true",
                             help="""Optionally, keep the temporary working directory and its
                             intermediate files rather than deleting them""",
                             default=False)
    vtoplparser.add_argument("--plink2", dest="plink2",
                             required=False,
                             help="""Optionally, specify the location of the plink2 executable
                             if it is not discoverable in your system PATH""",
                             default=None)

    # VCF > to > pos mode
    vtopparser = subVcfToParsers.add_parser("pos",
                                            parents=[p],
                                            add_help=False,
                                            help="Convert to pos format e.g., for tree ngsLD")
    vtopparser.add_argument("-i", dest="vcfFile",
                           required=True,
                           help="Location of VCF file to reformat")
    vtopparser.add_argument("-o", dest="outputFileName",
                           required=True,
                           help="Location to write reformatted file")
    vtopparser.add_argument("--header", dest="header",
                           required=False,
                           action="store_true",
                           help="Optionally, add a header to the output file",
                           default=False)
    vtopparser.add_argument("--keepM", dest="keepMultiallelic",
                           required=False,
                           action="store_true",
                           help="Optionally, keep multiallelic sites in the output file",
                           default=False)
    vtopparser.add_argument("--keepI", dest="keepIndels",
                           required=False,
                           action="store_true",
                           help="Optionally, keep indels in the output file",
                           default=False)
    
    # VCF > to > table mode
    vtotparser = subVcfToParsers.add_parser("table",
                                            parents=[p],
                                            add_help=False,
                                            help="Convert to table format e.g., for manual inspection")
    vtotparser.add_argument("-i", dest="vcfFile",
                            required=True,
                            help="Location of VCF file to reformat")
    vtotparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write reformatted file")
    vtotparser.add_argument("--sampleOrder", dest="sampleOrderFile",
                            required=False,
                            help="""Optionally, specify a text file listing the order of samples
                            (as columns) in the output table; default is to use the VCF header order""",
                            default=None)
    
    group_arguments(subParentParser)
    args = subParentParser.parse_args()
    
    # Split into mode-specific functions
    if args.mode == "bayescan":
        print("## variantopia.py - BayeScan results handling ##")
        raise NotImplementedError("Bayescan mode is not yet implemented")
        validate_b(args)
    elif args.mode == "kasp":
        print("## variantopia.py - KASP marker analysis ##")
        validate_k(args)
        kmain(args)
    elif args.mode == "msa":
        print("## variantopia.py - MSA file handling ##")
        validate_m(args)
        mmain(args)
    elif args.mode == "vcf":
        print("## variantopia.py - VCF file handling ##")
        validate_v(args)
        vmain(args)
    elif args.mode == "pangenome":
        print("## variantopia.py - pangenome file handling ##")
        validate_pan(args)
        panmain(args)
    elif args.mode == "plink":
        print("## variantopia.py - PLINK file handling ##")
        validate_pl(args)
        plmain(args)
    elif args.mode == "saige":
        print("## variantopia.py - SAIGE association testing ##")
        if args.saigeMode != "summarise": # summarise does not run SAIGE, and shares none of its arguments
            validate_sa(args)
        samain(args)
    
    # Print completion flag if we reach this point
    print("Program completed successfully!")

def group_arguments(parser):
    '''
    Splits the options of a parser, and of all its subparsers, into "required
    arguments" and "optional arguments" sections of their help, leaving -h and
    -v under "options". Members of a required mutually exclusive group (one of
    which must be given) are listed as required.

    Parameters:
        parser -- an argparse.ArgumentParser whose arguments have all been added
    '''
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for subparser in action.choices.values():
                group_arguments(subparser)
    
    options = parser._optionals
    movable = [ action for action in options._group_actions
                if not isinstance(action, (argparse._HelpAction, argparse._VersionAction, argparse._SubParsersAction)) ]
    if movable == []:
        return
    requiredInGroup = { action for group in parser._mutually_exclusive_groups if group.required
                        for action in group._group_actions }
    
    requiredGroup = parser.add_argument_group("required arguments")
    optionalGroup = parser.add_argument_group("optional arguments")
    for action in movable:
        options._group_actions.remove(action)
        if action.required or action in requiredInGroup:
            requiredGroup._group_actions.append(action)
        else:
            optionalGroup._group_actions.append(action)
    for group in [requiredGroup, optionalGroup]:
        if group._group_actions == []:
            parser._action_groups.remove(group)

def bmain(args):
    print("BayeScan handling complete!")

def kmain(args):
    # Split into sub-mode-specific functions
    if args.kaspMode == "check":
        print("## Check KASP marker placement and diagnosticity ##")
        validate_k_check(args)
        kasp_check(args)
    elif args.kaspMode == "design":
        print("## Design diagnostic KASP markers ##")
        validate_k_design(args)
        kasp_design(args)
    elif args.kaspMode == "autodesign":
        print("## Autodesign diagnostic KASP markers across chromosomes ##")
        validate_k_autodesign(args)
        kasp_autodesign(args)
    
    print("KASP analysis complete!")

def mmain(args):
    # Split into sub-mode-specific functions
    if args.msaMode == "plot":
        validate_m_plot(args)
        if args.msaPlotMode == "stats":
            print("## Plot MSA statistics ##")
            validate_m_plot_stats(args)
            msa_plot_stats(args)
        if args.msaPlotMode == "alignment":
            print("## Plot MSA alignment ##")
            validate_m_plot_alignment(args)
            msa_plot_alignment(args)
    
    elif args.msaMode == "report":
        validate_m_report(args)
        if args.msaReportMode == "per_variant":
            print("## Per-variant MSA variant report ##")
            validate_m_report_pv(args)
            msa_to_variant_report(args)
        elif args.msaReportMode == "per_sequence":
            print("## Per-sequence MSA variant report ##")
            validate_m_report_ps(args)
            msa_to_sequence_report(args)
    
    print("MSA analysis complete!")

def panmain(args):
    # Split into sub-mode-specific functions
    if args.panMode == "paint":
        print("## Paint progeny with inherited parental haplotypes ##")
        validate_pan_paint(args)
        pan_paint(args)
    if args.panMode == "plot":
        validate_pan_plot(args)
        if args.panPlotMode == "heterozygosity":
            print("## Plot of heterozygosity inheritance ##")
            validate_pan_plot_het(args)
            pan_plot_het(args)
        if args.panPlotMode == "inheritance":
            print("## Plot of haplotype inheritance ##")
            validate_pan_plot_inherit(args)
            pan_plot_inherit(args)
        if args.panPlotMode == "paint":
            print("## Circos plot of painted progeny haplotypes ##")
            validate_pan_plot_paint(args)
            pan_plot_paint(args)

def plmain(args):
    # Split into sub-mode-specific functions
    if args.plinkMode == "filter":
        print("## Filter PLINK dataset ##")
        validate_pl_filter(args)
        plink_filter(args)
    elif args.plinkMode == "king":
        print("## KING kinship of PLINK dataset ##")
        validate_pl_king(args)
        plink_king(args)
    elif args.plinkMode == "pca":
        print("## PCA of PLINK dataset ##")
        validate_pl_pca(args)
        plink_pca(args)
    elif args.plinkMode == "prune":
        print("## Prune PLINK dataset ##")
        validate_pl_prune(args)
        plink_prune(args)
    elif args.plinkMode == "qc":
        print("## PLINK dataset sample QC ##")
        validate_pl_qc(args)
        plink_qc(args)
    
    print("PLINK handling complete!")

def samain(args):
    # Split into sub-mode-specific functions
    if args.saigeMode == "calibrate":
        print("## Calibrate PC covariates for SAIGE ##")
        validate_sa_calibrate(args)
        saige_calibrate(args)
    elif args.saigeMode == "gwas":
        print("## SAIGE GWAS ##")
        validate_sa_gwas(args)
        saige_gwas(args)
    elif args.saigeMode == "summarise":
        print("## Summarise SAIGE GWAS results ##")
        validate_sa_summarise(args)
        saige_summarise(args)
    
    print("SAIGE handling complete!")

def vmain(args):
    # Split into sub-mode-specific functions
    if args.vcfMode == "copynum":
        validate_v_cn(args)
        if args.vcfCnMode == "plot":
            print("## VCF copy number inference plots ##")
            validate_v_cn_plot(args)
            copynum_plot(args)
    if args.vcfMode == "panel":
        print("## Curate a variant panel from VCF ##")
        validate_v_panel(args)
        vcf_panel(args)
    if args.vcfMode == "plot":
        print("## Plot VCF variant information ##")
        validate_v_plot(args)
        vcf_plot(args)
    if args.vcfMode == "relabel":
        print("## Update VCF sample and/or chromosome labels ##")
        validate_v_relabel(args)
        vcf_relabel(args)
    if args.vcfMode == "stats":
        print("## Generate VCF file statistics ##")
        validate_v_stats(args)
        vcf_stats(args)
    if args.vcfMode == "filter":
        print("## Filter VCF file ##")
        validate_v_filter(args)
        vcf_filter(args)
    if args.vcfMode == "haplotype":
        print("## VCF haplotype analysis ##")
        raise NotImplementedError("'vcf haplotype' mode not yet implemented")
    if args.vcfMode == "to":
        validate_v_to(args)
        if args.vcfToMode == "cf":
            print("## VCF to CF conversion ##")
            validate_v_to_cf(args)
            vcf_to_cf(args)
        elif args.vcfToMode == "geno":
            print("## VCF to Geno conversion ##")
            validate_v_to_geno(args)
            vcf_to_geno(args)
        elif args.vcfToMode == "msa":
            print("## VCF to MSA conversion ##")
            validate_v_to_msa(args)
            vcf_to_msa(args)
        elif args.vcfToMode == "plink":
            print("## VCF to PLINK2 conversion ##")
            validate_v_to_plink(args)
            vcf_to_plink(args)
        elif args.vcfToMode == "pos":
            print("## VCF to Pos conversion ##")
            validate_v_to_pos(args)
            vcf_to_pos(args)
        elif args.vcfToMode == "table":
            print("## VCF to Table conversion ##")
            validate_v_to_table(args)
            vcf_to_table(args)
    
    print("VCF handling complete!")

if __name__ == "__main__":
    main()
