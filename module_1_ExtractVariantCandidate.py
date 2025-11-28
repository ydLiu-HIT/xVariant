#!/usr/bin/env python
# coding=utf-8
import os
import sys
import argparse
import parameters as param
import shlex
from subprocess import PIPE
from collections import defaultdict, Counter
import gc
from time import time
from collections import defaultdict
from utils import *
from check import CheckFileExist
from data_preprocess import *

is_pypy = '__pypy__' in sys.builtin_module_names

SNP2S = {"A":"S", "a":"S", "C":"S", "c":"S", "G":"S", "g":"S", "T":"S", "t":"S", "I":"I", "D":"D", "N":"S", "n":"S", "S":"clip"}
def divide_candidate(in_repeat, item, pos, minCov_for_snp, minCov_for_indel, threshold):
    min_c_snp_HC, min_r_snp_HC, min_c_indel_HC, min_r_indel_HC, A, Ar, B, Br = threshold
    readC, refC, var, alleleC = item[0:4]
    biallelic_c = 4
    typ = var[0]
    if readC < 1: return "Filter"

    typ = SNP2S[typ]    
    if typ == "S":
        if alleleC < minCov_for_snp: return "Filter"

        if in_repeat: return "STR"
        
        if len(item) > biallelic_c:
            return "STR" if in_repeat else "LC"

        ratio = float(alleleC) / readC
        if readC >= min_c_snp_HC:
            return "HC" if ratio >= min_r_snp_HC else "LC" 
        elif readC >= A : 
            return "HC" if ratio >= Ar else "LC"
        else:
            return "LC"
    else:
        if alleleC < minCov_for_indel and len(var) < 11: return "Filter"
        
        if in_repeat: return "STR"
        
        ## long indel set LC
        if len(var) > 10: return "LC"

        if len(item) > biallelic_c: return "LC"

        ratio = float(alleleC) / readC
        if readC >= min_c_indel_HC: 
            return "HC" if ratio >= min_r_indel_HC else "LC"  #0.5
        elif readC >= B:
            return "HC" if ratio >= Br else "LC"
        else:
            return "LC"

class CandidateStdout(object):
    def __init__(self, handle):
        self.stdin = handle

    def __del__(self):
        self.stdin.close()

def set_threshold_base_options(min_c_snp_HC,min_r_snp_HC, min_c_indel_HC, min_r_indel_HC):
    A = min_c_snp_HC // 2
    Ar = min_r_snp_HC * 2 
    B = min_c_indel_HC // 2
    Br = min_r_indel_HC * 2
    Ar = Ar if Ar < 0.8 else 0.8
    Br = Br if Br < 0.8 else 0.8

    return A, Ar, B, Br

def set_threshold_base_ave_depth(ave_depth, min_r_snp_HC, min_r_indel_HC):
    min_c_snp_HC = int(ave_depth / 2)
    min_c_indel_HC = int(ave_depth / 2)

    #min_c_snp_HC = int(ave_depth * 0.4)
    #min_c_indel_HC = int(ave_depth * 0.4)

    A = min_c_snp_HC // 2
    Ar = min_r_snp_HC * 2 
    B = min_c_indel_HC // 2
    Br = min_r_indel_HC * 2
    Ar = Ar if Ar < 0.8 else 0.8
    Br = Br if Br < 0.8 else 0.8

    return [min_c_snp_HC, min_r_snp_HC, min_c_indel_HC, min_r_indel_HC, A, Ar, B, Br]

def get_first_and_last(base_list, key, refbase):
    first_p = base_list.index(key)
    last_p = len(base_list) - 1 - base_list[::-1].index(key)
    
    if DEBUG: print(first_p-1, last_p)
    
    alt_related, other_alt_related, non_ref_related = 0, 0, 0
    for i in range(first_p, last_p + 1):
        base = base_list[i]
        if base == key:
            alt_related += 1
        elif base[0] in "+-":
            other_alt_related += 1
    
    ref_related = (last_p - first_p + 2) - alt_related * 2 - other_alt_related * 2 - non_ref_related
    
    if DEBUG: print(alt_related, other_alt_related, ref_related)
    return alt_related, ref_related 

sig2sig = {'D':'-', 'I':'+'}
def change_support_for_homo_indels(base_list, candidate_item, refbase, in_repeat):
    changed = False
    readC, refC, var, alleleC = candidate_item[:4]
    if readC >= param.min_c_indel_HC and alleleC / readC > 0.5 and len(var) > 1:
        typ = var[0]
        alt = var[1:] if typ == 'I' else str(len(var) - 1)
        key = sig2sig[typ]+alt

        if DEBUG: print("key:", key)
        
        alt_related, ref_related = get_first_and_last(base_list, key, refbase)

        ratio = alt_related / (alt_related + ref_related)

        #if DEBUG: print(alt_related, ref_related, ratio)
        #print(alt_related, ref_related, ratio)

        if (in_repeat and ratio > param.MIN_RATIO_HET_TO_HOMO_IN_REPEAT) or (not in_repeat and ratio > param.MIN_RATIO_HET_TO_HOMO):
            new_alleleC = alleleC + int((readC - alleleC) * ratio)
            new_alleleC = new_alleleC if new_alleleC < readC else readC
            candidate_item[3] = new_alleleC
            changed = True

    return candidate_item, changed

def generate_candidate(chrName, pos, pileup_bases, pileup_bases_q, refSeq, refStart, reference_base, 
                        minRatio_snp, minRatio_indel, variantType, minBQ, in_repeat):
    sampleCnt = len(pileup_bases)
    candidates = list()
    
    for sample_id, sample_base in enumerate(pileup_bases):
        sample_base_q = pileup_bases_q[sample_id]
        base_idx = 0; base_idx_q = 0; base_list = list(); baseL = len(sample_base)
        base_filter = False; last_base = None
        while base_idx < baseL:
            base = sample_base[base_idx]
            if base in ".,": base = reference_base
            if base in "ACGTNacgtn#*":
                base = base.upper()
                base_q = ord(sample_base_q[base_idx_q]) - 33
                if base_q > minBQ:
                    base_list.append(base)
                    base_filter = False
                else:
                    base_filter = True; last_base = base
            elif base == '+' or base == '-':
                if base_filter: base_list.append(last_base) 
                base_idx += 1
                advance = 0
                #while True:
                while base_idx < baseL: 
                    num = sample_base[base_idx]
                    if num.isdigit():
                        advance = advance * 10 + int(num)
                        base_idx += 1
                    else:
                        break
                if base == '+':
                    base_list.append(base + sample_base[base_idx: base_idx + advance].upper())
                    base_idx += advance - 1
                elif base == '-':
                    base_list.append(base + str(advance))
                    base_idx -= 1
                base_idx_q -= 1

            #print(base_idx, base_idx_q, base, sample_base_q[base_idx_q], base_q)
            #elif base == '^':  # start of a read, next character is mapping quality
            #    base_idx += 1
            # elif base == '$': # end of read with '$' symbol
            base_idx += 1
            base_idx_q += 1

        alt_dict = defaultdict(int)
        pileup_dict = defaultdict(int)
        base_counter = Counter(base_list)
        if DEBUG: 
            print(base_list)
        depth, readDepth, indelDepth, refDepth = 0, 0, 0, 0
        ### strand 是否有用，Clair3将Strand作为一个因素
        for key, count in base_counter.items():
            if key[0] == '+':
                alt_dict['I' + key[1:]] += count
                pileup_dict['I'] += count
                indelDepth += count
                depth += count
            elif key[0] == '-':
                del_base = refSeq[pos - refStart + 1: pos - refStart + int(key[1:]) + 1]
                alt_dict['D' + del_base] += count
                pileup_dict['D'] += count
                indelDepth += count
                depth += count
            else:
                if key.upper() in 'ACGT':
                    pileup_dict[key.upper()] += count
                    depth += count
                    readDepth += count
                    if key.upper() == reference_base:
                        refDepth += count
                elif key in '#*':
                    depth += count
        pileup_list = sorted(list(pileup_dict.items()), key=lambda x: x[1], reverse=True)
        # print(pileup_list)
        # print(alt_dict)

        outC, haveCandidate = CheckCandaidate(chrName, pos, pileup_list, alt_dict, reference_base, minRatio_snp, minRatio_indel, 
                                                variantType, depth, readDepth, indelDepth, refDepth)  
        if haveCandidate:
            changed = False
            if DEBUG: print(outC)
            #print(outC)
            #print("in repeat:", in_repeat)
            if len(outC) < 5 and not in_repeat: 
                outC, changed = change_support_for_homo_indels(base_list, outC, reference_base, in_repeat)
            if DEBUG: print(outC)
            # candidates.append(outC)
            yield outC, changed
        else:
            if outC is None: # no read covered, ./.
                # candidates.append(False)
                yield False
            else:
                # candidates.append(True)
                yield True

def set_mpileup_params(minMQ, minBQ, flag, depth, is_cram, fin_ref):
    mq_option = ' --min-MQ {}'.format(minMQ)
    bq_option = ' --min-BQ {}'.format(minBQ)
    flags_option = ' --excl-flags {}'.format(flag)
    max_depth_option = ' --max-depth {}'.format(depth)
    ref_option = ' --fasta-ref {}'.format(fin_ref) if is_cram else ''
    BAQ_option = ' --no-BAQ' if is_cram else ''

    mpileup_param_dict = {"mq_option": mq_option, 
                          "bq_option":bq_option, 
                          "flags_option":flags_option, 
                          "max_depth_option": max_depth_option,
                          "ref_option": ref_option,
                          "BAQ_option": BAQ_option}
    
    return mpileup_param_dict

def split_rounds(sampleCnt, samples_per_round):
    valid_rounds = list()
    sample_start, sample_end = 0, 0
    while sample_end < sampleCnt:
        sample_start = sample_end
        sample_end = sample_start + samples_per_round
        if sample_end > sampleCnt:
            sample_end = sampleCnt
        valid_rounds.append([sample_start, sample_end])

    return valid_rounds

def MakeCandidates(args):
    bamList = args.fin_bam_list
    fin_ref = args.fin_ref
    chrName = args.chrName
    chrStart = args.chrStart
    chrEnd = args.chrEnd
    minBQ = args.minBQ
    minMQ = args.minMQ
    minRatio_snp = args.minRatio_snp
    minRatio_indel = args.minRatio_indel
    variantType = args.variantType
    max_depth = param.max_depth
    minCov_for_snp = args.minCov_for_snp
    minCov_for_indel = args.minCov_for_indel
    cal_depth = args.cal_depth 
    if not cal_depth:
        min_c_snp_HC = args.min_c_snp_HC
        min_c_indel_HC = args.min_c_indel_HC
    min_r_snp_HC = args.min_r_snp_HC
    min_r_indel_HC = args.min_r_indel_HC
    is_range_given = chrStart is not None and chrEnd is not None
    candidate_output_path = args.fout_can
    is_using_stdout_for_output_candidate = candidate_output_path == "PIPE"
    fin_repeat = args.fin_repeat is not None
    print_name_debug = args.print_name_debug
    samples_per_round = args.samples_per_round
    is_cram = args.is_cram
    expandRegion = param.expandRegion_L if args.long_reads else param.expandRegion

    logging.info("Now begin extracting variant candidates")

    # get contig length from fasta index .fai
    # set the refStart and refEnd
    Contig_dict = get_contig_length(fin_ref + ".fai")
    refStart, refEnd = reset_Start_End(chrStart, chrEnd, Contig_dict[chrName], expandRegion, is_range_given)
    
    t_repeat = 0; t_depth = 0
    # extract reference sequence from refStart to refEnd
    # get repeat regions from BED if supported
    RefSeq = get_reference_sequence(fin_ref, chrName, refStart, refEnd)
    if fin_repeat:
        repeatMask = get_repeat_region(args.fin_repeat, chrName, chrStart, chrEnd, RefSeq, refStart)
    else:
        repeatMask = None

    if args.fin_bam is not None:
        bam_file_path = [os.path.expanduser(args.fin_bam)]
        sampleCnt = 1
    else:
        sampleCnt, bam_file_path, sample_name_list = get_sample_count(bamList)

    # cal the average read depth for each sample in the interval using samtools 
    ts = time()
    if cal_depth:
        ave_depth_for_each_sample = cal_average_depth_from_samtools(bam_option, chrName, chrStart, chrEnd, minMQ, minBQ, sampleCnt)
        #print(ave_depth_for_each_sample)
    t_depth += time() - ts
    #logging.info("time_depth = %.2f" %(t_depth))
    # get threshold for classification, HC, LC
    threshold_dict = dict()
    if not cal_depth: 
        A, Ar, B, Br = set_threshold_base_options(min_c_snp_HC, min_r_snp_HC, min_c_indel_HC, min_r_indel_HC)
        for sample_id in range(sampleCnt):
            threshold_dict[sample_id] = [min_c_snp_HC, min_r_snp_HC, min_c_indel_HC, min_r_indel_HC, A, Ar, B, Br]
    else:
        for sample_id in range(sampleCnt):
            threshold_dict[sample_id] = set_threshold_base_ave_depth(ave_depth_for_each_sample[sample_id], min_r_snp_HC, min_r_indel_HC)

    if is_using_stdout_for_output_candidate:
        can_fp = CandidateStdout(sys.stdout)
    else:
        can_fpo = open(candidate_output_path, "wb")
        can_fp = subprocess_popen(shlex.split("{} -c".format(param.zstd)), stdin=PIPE, stdout=can_fpo)

    mpileup_params = set_mpileup_params(minMQ, 0, param.SAMTOOLS_VIEW_FILTER_FLAG, param.max_depth, is_cram, fin_ref)
 
    # split rounds according to samples_per_round to reduce memory usage
    final_candidates = defaultdict(list)
    valid_rounds = split_rounds(sampleCnt, samples_per_round)
    round_idx = 0
    for sample_start, sample_end in valid_rounds:
        t_s = time()
        #print(sample_start, sample_end)
        bam_option = " ".join(bam_file_path[sample_start:sample_end])
        tmp_sample_cnt = sample_end - sample_start
        round_candidates = work_core_per_round(bam_option, mpileup_params, is_range_given, 
                                           chrName, chrStart, chrEnd, RefSeq, refStart, 
                                           tmp_sample_cnt, minRatio_snp, minRatio_indel, 
                                           minCov_for_snp, minCov_for_indel, variantType, 
                                           minBQ, repeatMask, threshold_dict, sample_start)

        add_candidates_to_final(final_candidates, round_candidates, tmp_sample_cnt, sample_start)

        logging.info("Process round %d of samples (%d) in %.2f seconds" %(round_idx, tmp_sample_cnt, time()-t_s))
        round_idx += 1
        del round_candidates

    t_s = time()
    KEYs = sorted(list(final_candidates.keys()), key = lambda x:int(x.split('_')[-2]))
    for key in KEYs:
        candidate = final_candidates[key]
        outp = key + "|" + "|".join(candidate) + "\n"
        can_fp.stdin.write(outp)

    if not is_using_stdout_for_output_candidate:
        can_fp.stdin.close()
        can_fp.wait()
        can_fpo.close()

    logging.info("Writing the candidates to file in %.2f seconds" %(time() - t_s))


def add_candidates_to_final(final_candidates, round_candidates, sample_cnt, sample_start):
    for key in final_candidates.keys():
        if len(round_candidates[key]) == 0:
            final_candidates[key].extend(["#" for i in range(sample_cnt)])

    for key in round_candidates.keys():
        if len(final_candidates[key]) == 0:
            final_candidates[key] = ["#" for i in range(sample_start)] + round_candidates[key]
        else:
            final_candidates[key].extend(round_candidates[key])


def work_core_per_round(bam_option, mpileup_params, is_range_given, 
                        chrName, chrStart, chrEnd, RefSeq, refStart, 
                        sampleCnt, minRatio_snp, minRatio_indel, 
                        minCov_for_snp, minCov_for_indel, variantType, 
                        minBQ, repeatMask, threshold_dict, sample_start):
    # extract alignments of BAMs from chrStart to chrEnd using samtools mpileup
    # samtools mpileup options
    # reverse-del: deletion in forward/reverse strand were marked as '*'/'#'
    mq_option = mpileup_params["mq_option"]
    bq_option = mpileup_params["bq_option"]
    ref_option = mpileup_params["ref_option"]
    BAQ_option = mpileup_params["BAQ_option"]
    flags_option = mpileup_params["flags_option"]
    max_depth_option = mpileup_params["max_depth_option"]

    if is_range_given:
        samtools_mpileup_process = subprocess_popen(shlex.split(
            "samtools mpileup %s -r %s:%d-%d --reverse-del --no-output-ends --no-output-del " %(bam_option, chrName, chrStart, chrEnd) + mq_option + bq_option + flags_option + max_depth_option + ref_option + BAQ_option))
    else: # -b
        samtools_mpileup_process = subprocess_popen(shlex.split(
            "samtools mpileup %s -r %s --reverse-del --no-output-ends no-output-del" %(bam_option, chrName) + mq_option + bq_option + flags_option + max_depth_option + ref_option + BAQ_option))
    
    all_candidates = defaultdict(list)
    for row in samtools_mpileup_process.stdout:
        columns = row.strip().split('\t')
        pos = int(columns[1])
        if is_range_given and not (chrStart <= pos < chrEnd): continue

        reference_base = RefSeq[pos - refStart].upper()
        if reference_base not in "ACGT": continue

        pileup_bases = [columns[3*i + 1] for i in range(1, sampleCnt+1)]
        pileup_bases_q = [columns[3*i + 2] for i in range(1, sampleCnt+1)]

        header = "_".join([chrName, str(pos), reference_base])
        item_corss_samples = list()
        
        in_repeat = True if repeatMask is not None and repeatMask.overlaps(pos) else False
        candidates_generator = generate_candidate(chrName, pos, pileup_bases, pileup_bases_q, RefSeq, refStart, reference_base, minRatio_snp, minRatio_indel, variantType, minBQ, in_repeat)

        haveCandidate = False
        # for sample_id, outC in enumerate(candidates):
        sample_id = sample_start
        for outC in candidates_generator:
            if outC is True:
                item_corss_samples.append("#")
                sample_id += 1
                continue
            if outC is False:
                item_corss_samples.append("*")  # no read covered, ./.
                sample_id += 1
                continue 
            outC, changed = outC
            if changed: in_repeat = False 
            hc_or_lc = divide_candidate(in_repeat, outC, pos, minCov_for_snp, minCov_for_indel, threshold_dict[sample_id])
            if hc_or_lc != "Filter":
                outp = " ".join([str(x) for x in outC]) + " " + hc_or_lc
                item_corss_samples.append(outp)
                haveCandidate = True
            else:
                item_corss_samples.append("#")
            sample_id += 1

        if haveCandidate: all_candidates[header] = item_corss_samples

    samtools_mpileup_process.stdout.close()
    samtools_mpileup_process.wait()

    return all_candidates  

def process_low_signal_for_large_indel(mostAllele):
    allele, count = mostAllele
    
    len_allele = len(allele) - 1
    if len_allele >= param.LARGE_INDEL_RECAL_LEN_1:
        return True
    elif len_allele >=param.LARGE_INDEL_RECAL_LEN_2 and count >= 2:
        return True

    return False

def CheckCandaidate(chrName, pos, baseCount, alt_dict, refBase, minRatio_snp, minRatio_indel, variantType, 
                    depth, readDepth, indelDepth, refDepth):

    if refBase == "N": 
        return None, False 

    if readDepth <= 1: 
        return None, False
    
    if readDepth < indelDepth: readDepth = indelDepth
        
    haveCandidate = False
    outC = [readDepth, refDepth]

    call_indel = variantType in ["all", "indel"]
    call_snp = variantType in ["all", "snp"]

    denominator = depth
    if DEBUG: print(pos, denominator, baseCount, alt_dict)
    for vbase, count in baseCount:
        if vbase == refBase:
            continue
        elif vbase[0] in 'ID':
            pass_indel_af_1 =  True if (float(count) / denominator >= minRatio_indel) else False
            mostAllele = [k for k in alt_dict.items() if k[0][0] == vbase[0]]
            mostAllele = sorted(mostAllele, key = lambda x: x[1], reverse = True)
            pass_indel_af_2 = process_low_signal_for_large_indel(mostAllele[0])
            pass_indel_af = pass_indel_af_1 or pass_indel_af_2
            
            if DEBUG: print(pass_indel_af)
            if pass_indel_af and call_indel:
                #mostAllele = [k for k in alt_dict.items() if k[0][0] == vbase[0]]
                #mostAllele = sorted(mostAllele, key = lambda x: x[1], reverse = True)
                item = mostAllele[0]
                outC.extend([item[0],item[1]])
                if len(mostAllele) > 1:
                    T = item[1]
                    sec_item = mostAllele[1]
                    #if (sec_item[1] / T > 0.3) and (sec_item[1] / denominator >= minRatio_indel):
                    if (sec_item[1] / T > 0.2):
                        outC.extend([sec_item[0],sec_item[1]])

                # if len(mostAllele) == 1:
                #     item = mostAllele[0]
                #     outC.extend([item[0],item[1]])
                # else:
                #     T = mostAllele[0][1]
                #     for item in mostAllele[0:2]:
                #         if (item[1] / T > 0.3) and (item[1] / denominator >= minRatio_indel):
                #             outC.extend([item[0],item[1]])
                haveCandidate = True
        else:
            pass_snp_af = True if (float(count) / denominator >= minRatio_snp) else False
            if pass_snp_af and call_snp:
                outC.extend([vbase[0], count])
                haveCandidate = True

    return outC, haveCandidate

def main():
    parser = argparse.ArgumentParser(description="Generate variant candidates using alignments")
    parser.add_argument("--fin_bam_list", type=str, default=None,
                        help="List of sorted BAMs for joint calling, one of [--fin_bam_list, --fin_bam] is required, default: %(default)s")

    parser.add_argument("--fin_bam", type=str, default=None,
                        help="Run variant calling for single sample, one of [--fin_bam_list, --fin_bam] is required, default: %(default)s")

    parser.add_argument("--is_cram", action='store_true', default=False,
                        help="The input alignment file is in CRAM format")

    parser.add_argument("--fin_ref", type=str, default="ref.fa", required=True,
                        help="Reference fasta input, default: %(default)s")

    parser.add_argument("--fout_can", type=str, default="PIPE",
                        help="Variant candidate output, stdout by default, default: %(default)s")

    parser.add_argument("--fin_repeat", type=str, default=None,
                        help="Short tandem repeat and homopolymer intervals, default: %(default)s")

    parser.add_argument("--minMQ", type=int, default=param.minMQ,
                        help="Minimum Mapping Quality. Mapping quality lower than the setting will be filtered, default:%(default)d")
    
    parser.add_argument("--minBQ", type=int, default=param.minBQ,
                        help="Minimum base quality required to consider a base for calling, default:%(default)d")

    parser.add_argument("--minCov_for_snp", type=int, default=param.minCov_for_snp,
                        help="Minimum read counts required to call a snp, default:%(default)d")

    parser.add_argument("--minCov_for_indel", type=int, default=param.minCov_for_indel,
                        help="Minimum read counts required to call a indel, default:%(default)d")

    parser.add_argument("--minRatio_snp", type=float, default=param.minRatio_snp,
                        help="Minimum variant supported read count ratio for SNP, default:%(default)f")

    parser.add_argument("--minRatio_indel", type=float, default=param.minRatio_indel,
                        help="Minimum variant supported read count ratio for INDEL, default:%(default)f")

    parser.add_argument("--samples_per_round", type=int, default=param.sample_count_per_round,
                        help="The number of samples to be processd in one round, default:%(default)d")
    
    parser.add_argument("--cal_depth", action='store_true', default=False,
                        help="Using average alignment depth to classify the candidates. \
                              If set, min_c_snp_HC and min_c_indel_HC are unused")

    parser.add_argument("--min_r_snp_HC", type=float, default=param.min_r_snp_HC,
                        help="Min supporting reads count ratio to detect a high-confidence SNP variant candidate, default:%(default)f")
    
    parser.add_argument("--min_r_indel_HC", type=float, default=param.min_r_indel_HC,
                        help="Min supporting reads count ratio to detect a high-confidence indel variant candidate, default:%(default)f")
    
    parser.add_argument("--min_c_snp_HC", type=int, default=param.min_c_snp_HC,
                        help="Min supporting reads count to detect a high-confidence SNP variant candidate, default:%(default)d")
    
    parser.add_argument("--min_c_indel_HC", type=int, default=param.min_c_indel_HC,
                        help="Min supporting reads count to detect a high-confidence indel variant candidate, default:%(default)d")
    
    parser.add_argument("--chrName", type=str, default=None, required=True,
                        help="The name of reference to be processed, default:%(default)s")
    
    parser.add_argument("--chrStart", type=int, default=None,
                        help="The 1-based starting positions of the reference to be processed")

    parser.add_argument("--chrEnd", type=int, default=None,
                        help="The inclusive ending positions of the reference to be processed")
    
    parser.add_argument("--variantType", type=str, choices = ["snps", "indels", "all"], default="all",
                        help="Extract candidates of SNP, indel or all of small variant,[snp, indel, all], default: %(default)s")

    parser.add_argument("--long_reads", action='store_true', default=False, 
                        help="The running sample is sequenced by long sequencing technologies")

    parser.add_argument("--debug", action='store_true', default=False,
                        help="For debuging")
    
    parser.add_argument("--print_name_debug", action='store_true', default=False,
                        help="For debuging")

    args = parser.parse_args()
    if len(sys.argv[1:]) == 0:
        parser.print_help()
        sys.exit(1)

    setup_logging()

    global DEBUG

    DEBUG = args.debug

    # t_s = time()
    MakeCandidates(args)
    # t_e = time()
    #logging.info("[ExtractVariantCandidate] Finish region (%s:%d-%d) in %.2f seconds" %(args.chrName, args.chrStart, args.chrEnd, t_e - t_s))

if __name__ == "__main__":
    main()
