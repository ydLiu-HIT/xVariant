#!/usr/bin/env python
# coding=utf-8
''' 
 * All rights Reserved, Designed By HIT-Bioinformatics   
 * @Title:  psi-pipe.py
 * @author: Yadong Liu
 * @date: Jun 24th 2020
 * @version V1.0   
'''
import os
import sys
import argparse
import parameters as param
from intervaltree import IntervalTree
from collections import defaultdict

from command_options import *
from check import *

#majorContigs = {"chr"+str(a) for a in list(range(0,23))+["X","Y"]}.union({str(a) for a in list(range(0,23))+["X","Y"]})
majorContigs = {"chr"+str(a) for a in list(range(0,23))}.union({str(a) for a in list(range(0,23))})

VERSION = '1.0'
PROG = "XXX"

class maindp(object):
	'''
	Detailed descriptions of Psi-caller version and its parameters.

	'''

	USAGE="""\
	Fast and accurate SNP and indels detection for short Reads with %s.
	
	Current version: v%s
	Author: Yadong Liu
	Contact: ydliu@hit.edu.cn

	"""%(PROG, VERSION)

def load_GAP_in_GRCh38(fpath):
    gap_dict = defaultdict(IntervalTree)
    with open(fpath, 'r') as f:
        for line in f:
            line = line.strip().split('\t')
            chr, start, end = line[:3]
            start = int(start); end = int(end)
            gap_dict[chr].addi(start, end)

    return gap_dict

def update_start_end(gap_dict, contig_name, start, end):
    gaps = list(gap_dict[contig_name].overlap(start, end))
    #print(start, end, gaps)
    
    if len(gaps) == 0: return [start, end]
    
    sig = False
    mstart = start; mend = end
    for gap in gaps:
        gstart = gap.begin; gend = gap.end
        if gstart > mstart and gstart < mend:
            mstart = mstart; mend = gstart; sig = True
        
        if gend > mstart and gend < mend:
            mstart = gend; mend = mend; sig = True
    
    if sig: return [mstart, mend]
    else: return False

def run(args):
    basedir = os.path.dirname(__file__)
    EVCBin = basedir + '/' + "module_1_ExtractVariantCandidate.py"
    LHBin = basedir + '/' + "module_2_LocalHaplotype.py"
    pypyBin = CheckCmdExist(args.pypy)
    CheckBamsExist(args.fin_bam_list)
    fin_ref = CheckFileExist(args.fin_ref)
    fin_ref_fai = CheckFileExist(fin_ref, sfx=".fai")
    fin_repeat = args.fin_repeat
    if fin_repeat is not None:
        fin_repeat = CheckFileExist(args.fin_repeat)

    fin_bam_list = args.fin_bam_list
    minMQ = args.minMQ
    minBQ = args.minBQ
    variantType = args.variantType
    minRatio_snp = args.minRatio_snp
    minRatio_indel = args.minRatio_indel
    minCov_for_snp = args.minCov_for_snp
    minCov_for_indel = args.minCov_for_indel
    min_r_snp_HC = args.min_r_snp_HC
    min_r_indel_HC = args.min_r_indel_HC
    min_c_snp_HC = args.min_c_snp_HC
    min_c_indel_HC = args.min_c_indel_HC
    minCNT = args.minCNT
    windowSize = args.windowSize
    samples_per_round = args.samples_per_round
    is_cram = args.is_cram
    h5_support = args.h5_support
    non_human = args.non_human

    fin_library = args.fin_library
    perror_for_snp = args.perror_for_snp
    perror_for_indel = args.perror_for_indel
    region_chunk_size = args.chunkWidth
    maxAssemblyCount = args.maxAssemblyCount

    if not os.path.exists(args.workDir):
        os.makedirs(args.workDir)
    workDir = os.path.abspath(args.workDir)
    output_prefix = workDir + '/' if workDir[-1] != '/' else workDir
    output_prefix_m1 = output_prefix+"subtask_extract_candidate/"
    output_prefix_m2 = output_prefix+"subtask_joint_call/"
    output_prefix_all = output_prefix+"sbatch/"
    output_prefix_r1 = output_prefix+"candidates/"
    output_prefix_r2 = output_prefix+"vcfs/"
    output_prefix_h5 = output_prefix+"h5/"
    output_prefix_final = output_prefix+"final/"
    output_prefix_post = output_prefix+"post_process/"
    output_prefix_logs = output_prefix+"logs/"

    if not os.path.exists(output_prefix_m1):
        os.makedirs(output_prefix_m1)
    else:
        for filename in os.listdir(output_prefix_m1):
            file_path = os.path.join(output_prefix_m1, filename)
            os.remove(file_path)
    if not os.path.exists(output_prefix_m2):
        os.makedirs(output_prefix_m2)
    else:
        for filename in os.listdir(output_prefix_m2):
            file_path = os.path.join(output_prefix_m2, filename)
            os.remove(file_path)
    if not os.path.exists(output_prefix_all):
        os.makedirs(output_prefix_all)
    else:
        for filename in os.listdir(output_prefix_all):
            file_path = os.path.join(output_prefix_all, filename)
            os.remove(file_path)
    if not os.path.exists(output_prefix_r1):
        os.makedirs(output_prefix_r1)
    if not os.path.exists(output_prefix_r2):
        os.makedirs(output_prefix_r2)
    if not os.path.exists(output_prefix_h5):
        os.makedirs(output_prefix_h5)
    if not os.path.exists(output_prefix_final):
        os.makedirs(output_prefix_final)
    if not os.path.exists(output_prefix_post):
        os.makedirs(output_prefix_post)
    if not os.path.exists(output_prefix_logs):
        os.makedirs(output_prefix_logs)

    extract_variant_command_options = [
        pypyBin,
        EVCBin,
        CommandOption('fin_bam_list', fin_bam_list),
        CommandOption('fin_ref', fin_ref),
        CommandOption('fin_repeat', fin_repeat),
        CommandOption('minMQ', minMQ),
        CommandOption('minBQ', minBQ),
        CommandOption('minRatio_snp', minRatio_snp),
        CommandOption('minRatio_indel', minRatio_indel),
        CommandOption("variantType", variantType),
        CommandOption('minCov_for_snp', minCov_for_snp),
        CommandOption('minCov_for_indel', minCov_for_indel),
        CommandOption('min_r_snp_HC', min_r_snp_HC),
        CommandOption('min_r_indel_HC', min_r_indel_HC),
        CommandOption('min_c_snp_HC', min_c_snp_HC),
        CommandOption('min_c_indel_HC', min_c_indel_HC),
        CommandOption('samples_per_round', samples_per_round)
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
        CommandOption('fin_bam_list', fin_bam_list),
        CommandOption('fin_ref', fin_ref),
        CommandOption('fin_library', fin_library),
        CommandOption('fin_repeat', fin_repeat),
        CommandOption('minMQ', minMQ),
        CommandOption('minCNT', minCNT),
        CommandOption('windowSize', windowSize),
        CommandOption('maxAssemblyCount', maxAssemblyCount),
        CommandOption('perror_for_snp', perror_for_snp),
        CommandOption('perror_for_indel', perror_for_indel),
    ]

    if args.logging:
        local_haplotype_command_options.append(CommandOptionWithNoValue('logging'))
    if args.is_cram:
        local_haplotype_command_options.append(CommandOptionWithNoValue('is_cram'))
    if args.h5_support:
        local_haplotype_command_options.append(CommandOptionWithNoValue('h5_support'))
    if args.long_reads:
        local_haplotype_command_options.append(CommandOptionWithNoValue('long_reads'))

    regions = []
    if args.fin_regions is not None:
        regions = [c.strip() for c in args.fin_regions.strip().split(',')]

    if args.fin_gap is not None:
        gap_dict =  load_GAP_in_GRCh38(args.fin_gap)
    
    cmds_name = output_prefix+"command.log"
    task_name = output_prefix+"task.intervals"
    run_bash = output_prefix+"run.sh"
    vcfs_path = output_prefix_final+"vcfs.list"
    concat_cmd = output_prefix_final+"concat.sh"
    f_task_name = open(task_name, 'w')
    f_vcfs_path = open(vcfs_path, 'w')
    f_concat_cmd = open(concat_cmd, 'w')
    f_cmds_name = open(cmds_name, 'w')
    f_run_bash = open(run_bash, 'w')
    with open(fin_ref_fai, 'r') as fai_fp:
        for row in fai_fp:
            columns = row.strip().split("\t")
            contig_name = columns[0]
            if args.fin_regions is not None and contig_name not in regions: 
                continue 
            if not non_human and str(contig_name) not in majorContigs:
                continue

            region_start, region_end = 1, 0 
            contig_length = int(columns[1])
            while region_end < contig_length:
                process = False
                region_start = region_end+1
                region_end = region_start + region_chunk_size - 1
                if region_end > contig_length:
                    region_end = contig_length
                if args.fin_gap is not None:
                    ck = update_start_end(gap_dict, contig_name, region_start, region_end)
                    if ck is not False: 
                        region_start, region_end = ck
                        process = True
                else:
                    process = True
                
                if not process: continue
                
                task_m1_prefix = "%s.%s_%d_%d.sh" % (output_prefix_m1+"task", contig_name, region_start, region_end)
                task_m2_prefix = "%s.%s_%d_%d.sh" % (output_prefix_m2+"task", contig_name, region_start, region_end)
                task_all_prefix = "%s.%s_%d_%d.sh" % (output_prefix_all+"task", contig_name, region_start, region_end)
                output_m1 = "%s.%s_%d_%d.bin" % (output_prefix_r1+"can", contig_name, region_start, region_end)
                output_m2 = "%s.%s_%d_%d.vcf" % (output_prefix_r2+"var", contig_name, region_start, region_end)
                output_post = "%s.%s_%d_%d.vcf.gz" % (output_prefix_post+"var", contig_name, region_start, region_end)

                tname = "%s_%d_%d" % (contig_name, region_start, region_end)
                print(tname, file=f_task_name)
                print(output_post, file=f_vcfs_path)

                # module 1 task
                m1_additional_command_options = [
                    CommandOption('chrName', contig_name),
                    CommandOption('chrStart', region_start),
                    CommandOption('chrEnd', region_end),
                    CommandOption('fout_can', output_m1),
                ]
                with open(task_m1_prefix, 'w') as f:
                    print("#!/bin/bash", file=f)
                    print(command_string_from(extract_variant_command_options) + " " + command_string_from(m1_additional_command_options), file=f)

                # module 2 task
                m2_additional_command_options = [
                    CommandOption('chrName', contig_name),
                    CommandOption('chrStart', region_start),
                    CommandOption('chrEnd', region_end),
                    CommandOption('fin_can', output_m1),
                    CommandOption('fout_vcf', output_m2),
                    CommandOption('h5_path', output_prefix_h5) if h5_support else ' ',
                ]
                post_process_general_cmd = "bcftools norm -m +any %s --threads 1 --check-ref x -f %s | bcftools +fill-tags -Oz -o %s --threads 1 -- -t AC,AF,AN" %(output_m2, fin_ref, output_post)

                with open(task_m2_prefix, 'w') as f:
                    print("#!/bin/bash", file=f)
                    print(command_string_from(local_haplotype_command_options) + " " + command_string_from(m2_additional_command_options) + "\n", file=f)
                    print(post_process_general_cmd, file=f)

                # create sbatch script 
                with open(task_all_prefix, 'w') as f:
                    create_sbatch_task(f, task_m1_prefix, task_m2_prefix, output_prefix_logs, tname)
                
                print("generating subtask in the interval %s:%d-%d" %(contig_name, region_start, region_end)) 
    
    cohort_name = output_prefix_final + "cohort.vcf.gz"
    print("#!/bin/bash", file=f_concat_cmd)
    cmd = "bcftools concat -f %s --threads 4 -Oz -o %s" %(vcfs_path, cohort_name)
    print(cmd, file=f_concat_cmd)
    cmd = "tabix %s" % (cohort_name)
    print(cmd, file=f_concat_cmd)

    print("python " + " ".join(sys.argv), file=f_cmds_name)

    print("#!/bin/bash", file=f_run_bash)
    #### exec with slurm
    cmd = '''partition=$1\nmemory1=$2\nmemory2=$3'''
    print(cmd, file=f_run_bash)
    cmd = "for i in $(cat task.intervals); do bash sbatch/task.${i}.sh $partition $memory1 $memory2; done"
    print(cmd, file=f_run_bash)

    f_concat_cmd.close()
    f_task_name.close()
    f_vcfs_path.close()
    f_cmds_name.close()
    f_run_bash.close()

    os.system("chmod +x %s" %(run_bash))

def create_sbatch_task(f, task_m1_prefix, task_m2_prefix, output_prefix_logs, t_name):
    print("#!/bin/bash", file=f)
    print("\n", file=f)
    print("partition=$1", file=f)
    print("memory1=$2", file=f)
    print("memory2=$3", file=f)
    
    print("\n", file=f)
    print('echo "submit task in the interval %s"' %(t_name), file=f)

    print("\n", file=f)
    print('extract_variant_jobid=$(sbatch -p $partition --job-name=t1_%s --mem $memory1 --get-user-env --output=%s/t1_%s.log -N 1 -n 1 %s | tr -cd "[0-9]")' %(t_name, output_prefix_logs, t_name, task_m1_prefix), file=f)
    
    print("\n", file=f)
    print("while test -z $extract_variant_jobid; do usleep 500; done", file=f)
    print("usleep 500", file=f)
    
    print("\n", file=f)
    print('joint_call_jobid=$(sbatch -p $partition --job-name=t2_%s --mem $memory2 --get-user-env --output=%s/t2_%s.log -N 1 -n 1 --dependency=afterok:$extract_variant_jobid %s | tr -cd "[0-9]")' %(t_name, output_prefix_logs, t_name, task_m2_prefix), file=f)
    
    print("\n", file=f)
    print("while test -z $joint_call_jobid; do usleep 500; done", file=f)
    print("usleep 500", file=f)

def main():
    parser = argparse.ArgumentParser(prog="XXX",
            description=maindp.USAGE,
            formatter_class=argparse.RawDescriptionHelpFormatter)

    parser.add_argument('--version', '-v', 
		action = 'version', 
		version = '%(prog)s {version}'.format(version=VERSION))

    #*******Parameters of module_1_ExtractVariantCandidate.py****
    parser.add_argument("--fin_bam_list", 
            type=str, 
            required=True,
            help="List of sorted BAMs for joint calling, default: %(default)s")

    parser.add_argument("--is_cram", 
            action='store_true', 
            default=False,
            help="The input alignment file is in CRAM format")

    parser.add_argument("--fin_ref",
            type=str,
            required=True,
            help="Reference fasta input, [FASTA]")

    parser.add_argument("--workDir",
            type=str,
            required=True,
            help="Work-directory for distributed job")

    parser.add_argument("--fin_repeat", 
            type=str, 
            default=None,
            help="Short tandem repeat and homopolymer intervals, default: %(default)s")
    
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

    run(args)

if __name__ == "__main__":
    main()
