#!/usr/bin/env python
# coding=utf-8
import sys
import shlex
import logging
import argparse
import signal
import parameters as param
from time import time
from utils import setup_logging, subprocess_popen
from os.path import dirname

from command_options import *
from check import CheckCmdExist

class InstancesClass(object):
    def __init__(self):
        self.extract_variant_candidate = None
        self.local_haplotype = None

    def poll(self):
        self.extract_variant_candidate.poll()
        self.local_haplotype.poll()

c = InstancesClass()

def check_return_code(signum, frame):
    c.poll()
    #print >> sys.stderr, c.extract_variant_candidate.returncode, c.create_tensor.returncode, c.call_variant.returncode
    if c.extract_variant_candidate.returncode != None and c.extract_variant_candidate.returncode != 0:
        c.local_haplotype.kill()
        sys.exit("module_1_ExtractVariantCandidates.py exited with exceptions. Exiting...")

    if c.local_haplotype.returncode != None and c.local_haplotype.returncode != 0:
        c.extract_variant_candidate.kill()
        sys.exit("module_2_LocalHaplotype.py exited with exceptions. Exiting...")

    if (
        c.extract_variant_candidate.returncode == None or
        c.local_haplotype.returncode == None 
    ):
        signal.alarm(5)


def run(args):
    basedir = dirname(__file__)
    EVCBin = basedir + '/' + "module_1_ExtractVariantCandidate.py"
    LHBin = basedir + '/' + "module_2_LocalHaplotype.py"
    pypyBin = CheckCmdExist(args.pypy)

    fin_ref = args.fin_ref
    fin_repeat = args.fin_repeat
    fin_bam = args.fin_bam
    fin_sname = args.fin_sname
    chrName = args.chrName
    chrStart = args.chrStart
    chrEnd = args.chrEnd
    minMQ = args.minMQ
    minBQ = args.minBQ
    variantType = args.variantType
    minCov_for_snp = args.minCov_for_snp
    minCov_for_indel = args.minCov_for_indel
    min_r_snp_HC = args.min_r_snp_HC
    min_r_indel_HC = args.min_r_indel_HC
    min_c_snp_HC = args.min_c_snp_HC
    min_c_indel_HC = args.min_c_indel_HC
    minCNT = args.minCNT
    flanking = args.flanking
    windowSize = args.windowSize
    samples_per_round = args.samples_per_round
    is_cram = args.is_cram
    non_human = args.non_human

    fin_library = args.fin_library
    perror_for_snp = args.perror_for_snp
    perror_for_indel = args.perror_for_indel
    region_chunk_size = args.chunkWidth
    consensusMode = args.consensusMode
    maxAssemblyCount = args.maxAssemblyCount
    fout_vcf = args.fout_vcf

    #Exec
    extract_variant_command_options = [
        pypyBin,
        EVCBin,
        CommandOption('fin_bam', fin_bam),
        CommandOption('fin_ref', fin_ref),
        CommandOption('fin_repeat', fin_repeat),
        CommandOption('minMQ', minMQ),
        CommandOption('minBQ', minBQ),
        CommandOption("variantType", variantType),
        CommandOption('minCov_for_snp', minCov_for_snp),
        CommandOption('minCov_for_indel', minCov_for_indel),
        CommandOption('min_r_snp_HC', min_r_snp_HC),
        CommandOption('min_r_indel_HC', min_r_indel_HC),
        CommandOption('min_c_snp_HC', min_c_snp_HC),
        CommandOption('min_c_indel_HC', min_c_indel_HC),
        CommandOption('samples_per_round', samples_per_round),
        CommandOption('chrName', chrName),
        CommandOption('chrStart', chrStart),
        CommandOption('chrEnd', chrEnd),
    ]

    if args.cal_depth:
        extract_variant_command_options.append(CommandOptionWithNoValue('cal_depth'))
    if args.is_cram:
        extract_variant_command_options.append(CommandOptionWithNoValue('is_cram'))
    if args.long_reads:
        extract_variant_command_options.append(CommandOptionWithNoValue('long_reads'))

    local_haplotype_command_options = [
        pypyBin,
        LHBin,
        CommandOption('fin_bam', fin_bam),
        CommandOption('fin_sname', fin_sname),
        CommandOption('fin_ref', fin_ref),
        CommandOption('fin_library', fin_library),
        CommandOption('fin_repeat', fin_repeat),
        CommandOption('fin_can', "PIPE"),
        CommandOption('minMQ', minMQ),
        CommandOption('flanking', flanking),
        CommandOption('chrName', chrName),
        CommandOption('chrStart', chrStart),
        CommandOption('chrEnd', chrEnd),
        CommandOption('minCNT', minCNT),
        CommandOption('windowSize', windowSize),
        CommandOption('perror_for_snp', perror_for_snp),
        CommandOption('perror_for_indel', perror_for_indel),
        CommandOption("fout_vcf", fout_vcf),
    ]

    if args.long_reads:
        local_haplotype_command_options.append(CommandOptionWithNoValue('long_reads'))
    if args.logging:
        local_haplotype_command_options.append(CommandOptionWithNoValue('logging'))

    try:
        c.extract_variant_candidate = subprocess_popen(
            shlex.split(command_string_from(extract_variant_command_options))
        )

        c.local_haplotype = subprocess_popen(
            shlex.split(command_string_from(local_haplotype_command_options)),
            stdin=c.extract_variant_candidate.stdout
        )
    except Exception as e:
        print(e, file=sys.stderr)
        sys.exit("Failed to start required processes. Exiting...")

    signal.signal(signal.SIGALRM, check_return_code)
    signal.alarm(2)

    try:
        c.local_haplotype.wait()
        c.extract_variant_candidate.stdout.close()
        c.extract_variant_candidate.wait()
    except KeyboardInterrupt as e:
        print("KeyboardInterrupt received when waiting at calling.py, terminating all scripts.")
        try:
            c.local_haplotype.terminate()
            c.extract_variant_candidate.terminate()
        except Exception as e:
            print(e)

        raise KeyboardInterrupt
    except Exception as e:
        print("Exception received when waiting at calling.py, terminating all scripts.")
        print(e)
        try:
            c.local_haplotype.terminate()
            c.extract_variant_candidate.terminate()
        except Exception as e:
            print(e)

        raise e


def main():
    parser = argparse.ArgumentParser(prog="calling",
            description="Call variant using sorted bam",
            formatter_class=argparse.RawDescriptionHelpFormatter)
    
    #*******Parameters of single sample variant calling****
    parser.add_argument("--fin_bam", 
            type=str, 
            required=True,
            help="Sorted BAM for single sample variant calling, default: %(default)s")
    
    parser.add_argument("--fin_sname", 
            type=str, 
            required=True,
            help="The sample's name for single sample variant calling, default: %(default)s")

    parser.add_argument("--is_cram", 
            action='store_true', 
            default=False,
            help="The input alignment file is in CRAM format")

    parser.add_argument("--fin_ref",
            type=str,
            required=True,
            help="Reference fasta input, [FASTA]")

    parser.add_argument("--fout_vcf",
            type=str,
            required=True,
            help="The output vcf file.")

    parser.add_argument("--fin_repeat", 
            type=str, 
            default=None,
            help="Short tandem repeat and homopolymer intervals, default: %(default)s")
    
    parser.add_argument("--chrName", 
            type=str,
            default=None,
            required=True,
            help="Contig name of sequence to be processed")
    
    parser.add_argument("--chrStart", 
            type=int,
            default=None,
            help="The 1_based starting position of sequence to be processed")

    parser.add_argument("--chrEnd", 
            type=int,
            default=None,
            help="The 1_based inclusive ending position of sequence to be processed")

    parser.add_argument("--minMQ", 
            type=int, 
            default=param.minMQ,
            help="Minimum Mapping Quality. Mapping quality lower than the setting will be filtered, default:%(default)d")

    parser.add_argument("--minBQ", 
            type=int, 
            default=param.minBQ,
            help="Minimum average base quality required to consider a base for calling, default:%(default)d")

    parser.add_argument("--minCov_for_snp", 
            type=int, 
            default=param.minCov_for_snp,
            help="Minimum read counts required to call a snp, default:%(default)d")

    parser.add_argument("--minCov_for_indel",
            type=int,
            default=param.minCov_for_indel,
            help="Minimum read counts required to call a indel, default:%(default)d")

    parser.add_argument("--samples_per_round", 
            type=int, 
            default=param.sample_count_per_round,
            help="The number of samples to be processd in one round, default:%(default)d")

    parser.add_argument("--cal_depth", 
            action='store_true', default=False,
            help="Using average alignment depth to classify the candidates. \
                  If set, min_c_snp_HC and min_c_indel_HC are unused")

    parser.add_argument("--min_r_snp_HC", 
            type=float, 
            default=param.min_r_snp_HC,
            help="Min supporting reads count ratio to detect a high-confidence SNP variant candidate, default:%(default)f")

    parser.add_argument("--min_r_indel_HC", 
            type=float, 
            default=param.min_r_indel_HC,
            help="Min supporting reads count ratio to detect a high-confidence indel variant candidate, default:%(default)f")

    parser.add_argument("--min_c_snp_HC", 
            type=int, 
            default=param.min_c_snp_HC,
            help="Min supporting reads count to detect a high-confidence SNP variant candidate, default:%(default)d")

    parser.add_argument("--min_c_indel_HC", 
            type=int, 
            default=param.min_c_indel_HC,
            help="Min supporting reads count to detect a high-confidence indel variant candidate, default:%(default)d")

    parser.add_argument("--minRatio_snp", 
            type=float,
            default=param.minRatio_snp,   ## previouse use 0.125 as default
            help="Minimum variant supported read count ratio for SNP, default:%(default)f")

    parser.add_argument("--minRatio_indel", 
            type=float,
            default=param.minRatio_indel,   ## previouse use 0.125 as default
            help="Minimum variant supported read count ratio for INDEL, default:%(default)f")

    parser.add_argument("--variantType", 
            choices = ["all", "snp", "indel"], 
            type = str,
            default="all",
            help="Extract candidates of SNP, indel or all of small variant, default: %(default)s")

    parser.add_argument("--chunkWidth", 
            type=int, 
            default=param.chunk_size,
            help="Reference length to detect candidate in one loop, default:%(default)d")

    parser.add_argument("--pypy", 
            type=str, 
            default="python",
            help="Path to python interpreter, default:%(default)s")
    
    parser.add_argument("--non_human", 
            action='store_true', 
            default=False,
            help="The running sample is not human")
    
    parser.add_argument("--long_reads", 
            action='store_true', 
            default=False,
            help="The running sample is sequenced by long sequencing technologies")

    parser.add_argument("--fin_regions", 
            type=str, 
            default=None,
            help="list of regions (contig names) to be processed, separeted by comma without any blank space, default:%(default)s")
    
    parser.add_argument("--fin_gap", 
            type=str, 
            default=None,
            help="Gaps in the Assemblies will be discard to call variants, default:%(default)s")
    
    #*******Parameters of module_2_LocalHaplotype.py****
    parser.add_argument("--fin_library", 
            type=str, 
            default=None,
            help="Haplotypes index library path, default: %(default)s")

    parser.add_argument("--windowSize", 
            type=int, 
            default=param.windowSize,
            help="Window size for haplotype generation, default: %(default)s")

    parser.add_argument("--h5_support", 
            action='store_true', 
            default=False,
            help="Store the temporary alignments used for complex region variant calling using h5py")

    parser.add_argument("--perror_for_snp", 
            type=float, 
            default=param.perror_for_snp,
            help="P-error is the probability of observing a heterozygote SNP, default:%(default)f")

    parser.add_argument("--perror_for_indel", 
            type=float,
            default=param.perror_for_snp,
            help="P-error is the probability of observing a heterozygote indel, default:%(default)f")

    parser.add_argument("--minCNT", 
            type=int, 
            default=param.minCNT,
            help="Minimum read counts required to call a variant, default:%(default)d")

    parser.add_argument("--flanking", 
            type=int, 
            default=param.flanking,
            help="Flanking base pairs around variant site which need to be extract for multiple sequence alignment, default: %(default)d")

    parser.add_argument("--consensusMode", 
            choices = ["poa", "assembly"], 
            type = str, 
            default=param.consensusMode,
            help="The method for generating consensus, default: %(default)s")

    parser.add_argument("--maxAssemblyCount", 
            type=int, 
            default=param.maxAssemblyCount,
            help="The maximal number of assembled contigs for local assembly, default:%(default)d")

    parser.add_argument("--logging", 
            action='store_true', 
            default=False,
            help="For logging information")


    args = parser.parse_args()
    if len(sys.argv[1:]) == 0:
        parser.print_help()
        sys.exit(1)
    
    setup_logging()
    t_s = time()
    run(args)
    t_e = time()
    logging.info("[calling.py] Finish joint calling of genomic region (%s:%d-%d) in %.2f seconds" %(args.chrName, args.chrStart, args.chrEnd, t_e - t_s))


if __name__ == "__main__":
    main()
