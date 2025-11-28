#!/usr/bin/env python
# coding=utf-8

import os
import sys
import gc
import shlex
import argparse
import math
from check import CheckFileExist
import numpy as np
from time import time
from copy import deepcopy
from functools import reduce
from collections import defaultdict, Counter
import parameters as param
from hdf5 import *
from utils import *
from math_func import *
from module_2_utils import *
from mantaAss_module import mantaAss
import hapLoader as hl 

time_search_query = 0
time_local_seq = 0
time_consensus = 0
time_nogap = 0
time_bys = 0

is_pypy = '__pypy__' in sys.builtin_module_names

Genotype = ["0/0", "0/1", "1/1", '0/2', '1/2', '2/2']
is_MSA = 0
MISSING_GENOTYPE = './.'
HOMOREF_GENOTYPE = '0/0'
HOMOALT_GENOTYPE = '1/1'
HETEALT_GENOTYPE = '0/1'

def PypyGCCollect(signum, frame):
    gc.collect()
    signal.alarm(60)

class Hap_library():
    def __init__(self, hap_index_loader, hap_string_loader, window_begin, window_end, region_st, region_length):
        self.hap_index_loader = hap_index_loader
        self.hap_string_loader = hap_string_loader
        self.window_begin = window_begin
        self.window_end = window_end
        self.region_st = region_st
        self.region_length = region_length

class alternative_instance():
    def __init__(self, altB, altC, varT):
        self.altB = altB
        self.altC = int(altC)
        self.varT = varT

class candidate_instance():
    def __init__(self, pos, refB, readC, refC, altinfo=None, altB=None, altC=None, varT=None):
        self.pos = int(pos)
        self.refB = refB
        self.readC = int(readC)
        self.refC = int(refC)
        self.canType = None
        if altinfo is not None:
            self.altinfo = self.parse_altinfo(altinfo[:-1])
            self.canType = altinfo[-1]
        elif altB is not None and altC is not None and varT is not None:
            self.altinfo = [alternative_instance(altB, altC, varT)]

        self.grade = -1

        self.genotyp_likelihood = list()
        self.genotype = None

        self.genotyp_likelihood_recal = list()
        self.genotype_recal = None

        self.genotype_quality = None
        self.variant_quality = None
        self.phred_scaled_genotype_likelihoods = list()

    def parse_altinfo(self, altinfo):
        alt_list = list()
        infoLen = len(altinfo) // 2
        for i in range(infoLen):
            altB = altinfo[2*i]
            altC = int(altinfo[2*i+1])
            varT = "S" if altB[0] not in "ID" else altB[0]
            alt = alternative_instance(altB, altC, varT)
            alt_list.append(alt)
        return alt_list

    def set_variant_info(self, GL, GT, GQ, QUAL):
        self.genotyp_likelihood = GL 
        self.genotype = GT
        self.genotype_quality = GQ
        self.variant_quality = QUAL

class Haplotypes():
    ## store haplotype and variants of it in window
    def __init__(self, hapseq, varlist, windowS, windowE, from_index=False):
        self.hapseq = hapseq
        self.varlist = varlist   # list of var keys
        self.from_index = from_index

class sample_instance():
    def __init__(self):
        self.candidates_in_window = defaultdict(int)
        self.missings_in_window = defaultdict(bool)
        self.hapList = list()  ## list of haplotypes
        self.easy_region = True
        self.ReadTree = list()

    def add_candidate(self, candidate):
        key = "_".join([str(candidate.pos), candidate.refB, candidate.altinfo[0].altB]) 
        #if self.candidates_in_window[str(candidate.pos)] != 0:
        #    key = str(candidate.pos) + "_0"
        #else:
        #    key = str(candidate.pos)
        self.candidates_in_window[key] = candidate

    def add_missing(self, pos):
        self.missings_in_window[pos] = True

    def get_candidate_count(self):
        return len(self.candidates_in_window)

    def onlyContainHC(self):
        for i in self.candidates_in_window.values():
            if i.canType != "HC":
                return False

        return True    

    def setVariantsForHC(self, interval, P_ERROR):
        oldkey = list(self.candidates_in_window.keys())
        for k in oldkey:
            candidate = self.candidates_in_window[k]
            refC, altC, refB, altB, varT = assign_ref_alt(candidate)
            GL, GT = cal_gt(refC, [altC], P_ERROR[varT], P_ERROR[varT])
            GT, GQ, QUAL, PL = computer_quals(GL, 2)

            key = "_".join([str(candidate.pos), refB, altB])
            # whether this variant candidate has exist in Haplotype index
            exist_in_hap = True if len(interval.variants[key]) > 0 else False
            grade = variant_grade(exist_in_hap, GQ)

            candidate.set_variant_info(GL, GT, GQ, QUAL)
            candidate.grade = grade

            self.candidates_in_window[key] = self.candidates_in_window.pop(k)

    def setVariantsForLC(self, interval, varList, P_ERROR):        
        self.candidates_in_window = defaultdict(int)
        for vardict in varList:
            for vid, varinfo in vardict.items():
                refPos, refB, altB = vid.split('_')
                res, supportCnt, rejectCnt = varinfo
                GT, GQ, QUAL, GL, PL = res
                readC = supportCnt + rejectCnt
                can = candidate_instance(refPos, refB, readC, rejectCnt, altB=altB, altC=supportCnt, varT="S")
                can.set_variant_info(GL, GT, GQ, QUAL)
                        
                # whether this variant candidate has exist in Haplotype index
                exist_in_hap = True if len(interval.variants[vid]) > 0 else False
                can.grade = variant_grade(exist_in_hap, GQ)

                self.add_candidate(can)

    def hetVariantCount(self):
        return sum([1 if i.genotype == HETEALT_GENOTYPE else 0 for i in self.candidates_in_window.values()])

    #refPos, rseq, qseq, 'D', op_l
    def get_var_list_for_HC(self):
        hapVar0 = list(); hapVar1 = list(); het = False
        for variant in self.candidates_in_window.values():
            pos = variant.pos
            refB = variant.refB 
            altB = variant.altinfo[0].altB
            varT = variant.altinfo[0].varT
            if variant.genotype == HOMOALT_GENOTYPE:
                hapVar0.append([pos, refB, altB, varT, 0])
                hapVar1.append([pos, refB, altB, varT, 0])
            elif variant.genotype == HETEALT_GENOTYPE:
                het = True
                hapVar1.append([pos, refB, altB, varT, 0])
        if het:
            return [hapVar0, hapVar1]
        else:
            return [hapVar0]

    def phaseAccordingSupportEvidence(self, queries, refSeq, refStart, windowS):
        candidates_in_window = list(self.candidates_in_window.values())

        Start = candidates_in_window[0].pos;
        End = candidates_in_window[-1].pos;
        maxReadCnt = 20  # the maximal number of reads were used
        targetReads = fetchSpanningReads(queries, Start, End, maxReadCnt)
        # print("target reads cnt = ", len(targetReads))
        canList = localPileup(targetReads, candidates_in_window, refSeq, refStart, windowS)

        return canList

    def setHaplotypeForHC(self, queries, refSeq, refStart, windowS, windowE, hap_ids):
        ### ydliu 2020.4.3
        # 判断窗口内所有变异是否为1/1，如果是直接替换变异碱基；如果否，如果只有一个变异，生成两个单体型；
        # 如果多个杂合变异，提取局部测序片段，判断变异组合方式
        ###
        if self.hetVariantCount() < 2: # no more than 2 het variant
            canList = self.get_var_list_for_HC()
            self.hapList = constructHaplotypeAccordingVariantList(canList, refSeq, refStart, windowS, windowE, hap_ids)
        else: # more than 2 het variant, abpoa was used for phasing
            canList = self.phaseAccordingSupportEvidence(queries, refSeq, refStart, windowS)
            self.hapList = constructHaplotypeAccordingVariantList(canList, refSeq, refStart, windowS, windowE, hap_ids)

class Intervals():
    def __init__(self, windowS, windowE, ref_seq):
        self.windowS = windowS
        self.windowE = windowE
        self.candidate_in_samples = dict()
        self.haplotypes = defaultdict(int)  # list of Haplotypes, store in dict, key = pos_ref_alt+pos_ref_alt+....
        self.variants = defaultdict(set) # list of variants, store the hap_id of haplotypes contain the variant
        self.variants_across_samples = defaultdict(set) # key = var position, value record which sample contain this variant
        self.variants_across_sites = defaultdict(dict) # the init genotypes across site
        self.genotype_across_sites = defaultdict(dict)
        self.prior_across_sites = defaultdict(int)
        self.set_reference_haplotype(ref_seq)

    def set_reference_haplotype(self, ref_seq):
        ref_hap = Haplotypes(ref_seq, [], self.windowS, self.windowE)
        hap_id = "REF"
        self.haplotypes[hap_id] = ref_hap

    def add_samples(self, sampleDict, sampleCnt):
        # for sample_id in range(sampleCnt):
        #     self.candidate_in_samples.append(sampleDict[sample_id])
        self.candidate_in_samples = sampleDict

    def get_sample_candidate(self, sample_id):
        return self.candidate_in_samples[sample_id]  ## get the sample_instance in the interval

    def add_haplotypes_info_from_sample(self, sample):
        ## add the reference haplotype without any variant into the hap list
        #ref_hap = Haplotypes(refseq, [], windowS, windowE)
        for hap in sample.hapList:
            hap_id = "_".join(hap.varlist)
            if self.haplotypes[hap_id] == 0:
                self.haplotypes[hap_id] = hap
                for v in hap.varlist:
                    self.variants[v].add(hap_id)

    def add_haplotypes_info_from_library(self, hap_list, var_list, reference_sequence, refStart):
        hap_cnt = len(hap_list)
        for i in range(hap_cnt):
            hapseq = bytes.decode(hap_list[i])
            varlist = [bytes.decode(var) for var in var_list[i]]
            if not vaild_haplotype_variants(varlist, reference_sequence, refStart): continue
            # varlist = sorted(varlist, key=lambda x:int(x.split('_')[0]))
            
            hap_id = "_".join(varlist)
            if self.haplotypes[hap_id] == 0:
                self.haplotypes[hap_id] = Haplotypes(hapseq, varlist, self.windowS, self.windowE, from_index=True)
                for v in varlist:
                    self.variants[v].add(hap_id)

def max_indel_length(candidates_in_window):
    indL = 0; ifindel = False
    for i in candidates_in_window:
        refB = i.refB
        for j in i.altinfo:
            varT = j.varT
            if varT in "ID":
                ifindel = True
            if varT == "D":
                vlen = len(j.altB) - 1

                indL = vlen if indL < vlen else indL

    return ifindel, indL

def candidate_generator(fin_can, is_range_given, refStart, refEnd):
    # input format
    is_read_file_from_standard_input = fin_can == "PIPE"
    if is_read_file_from_standard_input:
        candidate_file_path_output = sys.stdin
    else:
        candidate_file_path_process = subprocess_popen(shlex.split("{} -fdc {}".format(param.zstd, fin_can)))  # zstd
        candidate_file_path_output = candidate_file_path_process.stdout

    # output generator
    for row in candidate_file_path_output:
        POS = int(row.split('|')[0].split('_')[-2])
        if is_range_given and not (POS > refStart and POS < refEnd): continue
        yield row.strip()

    if not is_read_file_from_standard_input:
        candidate_file_path_output.close()
        candidate_file_path_process.wait()

def checksoft_and_realign(ref, rS, queries, Start, End):
    for l in queries:
        POS, POSEND, SEQ, CIGAR = l[0:4]
        advance = 0
        leftClip = 0; rightClip = 0; isleft = True

        ## for read with large soft clipping
        for m in str(CIGAR):
            if m.isdigit():
                advance = advance * 10 + int(m)
                continue
            if m == "S":
                if isleft: leftClip = advance 
                else: rightClip = advance
            else:
                isleft = False
            advance = 0
        
        thre = 10; re = False
        sv_sim = 50
        if leftClip > thre and rightClip > thre:
            ps = POS-sv_sim - leftClip; pe = POSEND+sv_sim+rightClip; re = True
        elif leftClip > thre:
            ps = POS-sv_sim-leftClip; pe = POSEND; re = True
        elif rightClip > thre:
            ps = POS; pe = POSEND+sv_sim+rightClip; re = True
    
        if re:
            tseq = str(ref[ps+1-rS:pe+1-rS])
            reali = ksw2_aligner(SEQ, tseq, 4)
            # if Sig:
            #     print("preCigar:", CIGAR, POS, POSEND)
            #     print("query:", SEQ)
            #     print("target:", tseq)
            #     print("realign:", reali[1], ps, pe)
            l[0] = ps; l[1] = pe; l[3] = reali[1]


#refPos, rseq, qseq, 'D', op_l
def connectSeqAccordingVariantList(variantList, refSeq, refStart, windowS, windowE, hap_ids):
    if len(variantList) == 0:
        return None 

    keys = list()
    for var in variantList:
        key = "_".join([str(var[0]), var[1], var[2]])
        keys.append(key)
    hap_id = "_".join(keys)
    if hap_ids[hap_id] == 1:
        # print("hap_id %s exist!" %(hap_id))
        return None 

    # print("hap_id %s not exist!" %(hap_id))
    hapSeq = ""; hapVar = list()
    seqFrom = windowS - refStart; seqStart = seqFrom
    for var in variantList:
        key = "_".join([str(var[0]), var[1], var[2]])
        hapVar.append(key)
        key = int(var[0]) - windowS
        if var[3] == "D":
            hapSeq += refSeq[seqFrom:seqStart+key+1]
            seqFrom = seqStart + key + len(var[1])
        else:
            hapSeq += refSeq[seqFrom:seqStart+key] + var[2]
            seqFrom = seqStart + key + 1

    hapSeq += refSeq[seqFrom:windowE - refStart + 1]

    return Haplotypes(hapSeq, hapVar, windowS, windowE)

def constructHaplotypeAccordingVariantList(canList, refSeq, refStart, windowS, windowE, hap_ids):
    haps = list()
    for hapCandidates in canList:
        if len(hapCandidates) > 0:
            hap = connectSeqAccordingVariantList(hapCandidates, refSeq, refStart, windowS, windowE, hap_ids) 
            if hap is not None:
                haps.append(hap)

    return haps

def fetchSpanningReads(queries, Start, End, maxReadCnt):
    targetReads = list()
    cnt = 0
    for l in queries:
        s, e = l[:2]
        if s < Start and e > End:
            targetReads.append(l)
            #### 这是一个加速的设置。 后期：是否可以根据两个杂合变异，支持变异的片段和支持reference的片段差，直接确定单体型，速度更快
            if cnt > maxReadCnt: break
            cnt += 1
    return targetReads

def get_candaidate_according_position(pos_list, candidates):
    can_idx = 0
    overlap_list = list()
    for pos in pos_list:
        while can_idx < len(candidates):
            if pos == candidates[can_idx].pos:
                overlap_list.append(can_idx)
                break
            can_idx += 1

    return overlap_list

def localPileup(targetReads, candidates, RefSeq, refStart, windowS):
    pileup = defaultdict(list)

    readid = 0
    for l in targetReads:
        POS, _, SEQ, CIGAR = l[:4]
        refPos = POS; queryPos = 0
        advance = 0
        for c in str(CIGAR):
            if c.isdigit():
                advance = advance * 10 + int(c)
                continue
                
            if c == "S":
                queryPos += advance
            elif c == "=":
                refPos += advance; queryPos += advance
            elif c == "X":
                for _ in range(advance):
                    tbase = SEQ[queryPos]
                    pileup[refPos].append([readid, "S"+tbase])
                    refPos += 1; queryPos += 1
            elif c == "M":
                for _ in range(advance):
                    tbase = SEQ[queryPos]
                    rbase = evc_base_from(RefSeq[refPos + 1 - refStart])
                    if tbase != rbase:
                        pileup[refPos].append([readid, "S"+tbase])
                    refPos += 1; queryPos += 1
            elif c == "I":
                if advance < param.maximum_variant_length:
                    pileup[refPos-1].append([readid, "I"+SEQ[queryPos:queryPos+advance]])
                queryPos += advance
            elif c == "D":
                if advance < param.maximum_variant_length:
                    pileup[refPos-1].append([readid, "D"+RefSeq[refPos + 1 - refStart: refPos + 1 + advance - refStart]])
                refPos += advance
            advance = 0
        readid += 1
    # print(pileup)
    stats = defaultdict(set)
    homoList = list()
    # refB, altB, refC, altC, varT, GT, loci
    for var in candidates:        
        pos = var.pos
        if var.genotype == HOMOALT_GENOTYPE:
            homoList.append(pos)
            continue
        varT = var.altinfo[0].varT
        altB = var.altinfo[0].altB
        refB = var.refB
        if varT == "S":
            allele = "S"+altB
        elif varT == "D":
            allele = "D"+refB[1:]
        elif varT == "I":
            allele = "I"+altB[1:]
        for c in pileup[pos-1]:
            if c[1] == allele:
                stats[pos].add(c[0])

    #refPos, rseq, qseq, 'D', op_l
    keys = sorted(stats.keys())
    # print("stats:", stats)

    if len(keys) < len(candidates): # no reads cover all the variant, constrcut_Haplotype_for_single_variant
        varList = list()
        variant_groups = group_variant_by_distance(candidates, variant_group_distance=6)
        for sid, eid in variant_groups:
            vl = [[var.pos, var.refB, var.altinfo[0].altB, var.altinfo[0].varT, 0] for var in candidates[sid:eid]]
            varList.append(vl)

        return varList

    hap1Var = [keys[0]]; hap2Var = list()
    set1 = stats[keys[0]]; L1 = len(set1)
    for i in range(1,len(keys)):
        set2 = stats[keys[i]]; L2 = len(set2)
        ove = set1 & set2; Lo = len(ove)
        if Lo > L1 / 2 or Lo > L2 / 2:
            hap1Var.append(keys[i])
        else:
            hap2Var.append(keys[i])

    hap1Var += homoList; hap2Var += homoList
    hap1Var = sorted(hap1Var); hap2Var = sorted(hap2Var)
    var1List = list()
    h1 = get_candaidate_according_position(hap1Var, candidates)
    for i in h1:
        var = candidates[i]
        var1List.append([var.pos, var.refB, var.altinfo[0].altB, var.altinfo[0].varT, 0])

    var2List = list()
    h2 = get_candaidate_according_position(hap2Var, candidates)
    for i in h2:
        var = candidates[i]
        var2List.append([var.pos, var.refB, var.altinfo[0].altB, var.altinfo[0].varT, 0])

    return [var1List, var2List]

def getLocalSeq(ref, rS, queries, candi, Start, End, useBaseQuality, useAllReads, flank):
    queryCover = list(); queryPart = list()
    qualCover = list(); qualPart = list()
    cnt = 0; cnt_spanning = 0
    for l in queries:
        POS, POSEND, SEQ, CIGAR = l[:4]
        if useBaseQuality: QUAL = l[-1]

        if POS > End or POSEND < Start: continue 

        refStart = POS; readStart = 0
        ExtractStart = readStart; ExtractEnd = 0 
        flagS = False; flagE = True; inner = True; spanS = False; spanE = False; spanning = False; leftClip = True
        if refStart < Start: flagS = True 

        op_l = 0; lastop = 0; lastopl = 0
        for m in str(CIGAR):
            if m.isdigit():
                op_l = op_l * 10 + int(m)
                continue

            if m == "S":
                readStart += op_l
                #if leftClip: ExtractStart += op_l
                leftClip = False
            elif m == "M" or m == "=" or m == "X":  # M, X, =
                refStart += op_l
                readStart += op_l
                leftClip = False
            elif m == "I": # I
                readStart += op_l
                leftClip = False
            elif m == "D": # D
                refStart += op_l
                leftClip = False
            lastop = m; lastopl = op_l
            op_l = 0
            
            # cal start
            if refStart < Start: continue 
            elif flagS:
                if m == "M" or m == "=" or m == "X":
                    ExtractStart = readStart - (refStart - Start)
                else:
                    ExtractStart = readStart
                flagS = False
                spanS = True
            # cal end
            if refStart >= End:
                if m == "M" or m == "=" or m == "X":
                    ExtractEnd = readStart - (refStart - End)
                else:
                    ExtractEnd = readStart
                flagE = False
                spanE = True
                break
            else:
                ExtractEnd = readStart
        #if flagE:
        #    if lastop == "S" or lastop == "I":
        #        ExtractEnd = readStart - lastopl
        #    else:
        #        ExtractEnd = readStart

        Lread = ExtractEnd - ExtractStart
        Lref = End - Start

        if spanS and spanE: spanning = True
        
        if cnt < param.max_depth and Lread > param.MIN_READ_LEN_FOR_ASSEMBLY:
            if spanning:
                cnt_spanning += 1
                queryCover.append(bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
                #queryCover.append(SEQ[ExtractStart: ExtractEnd])
                if useBaseQuality:
                    qualCover.append(QUAL[ExtractStart: ExtractEnd])
                    #print(l[-2], bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
            else:
                if useAllReads:
                    if Lread > flank:
                        if (spanS and End - refStart < 5) or (spanE and POS - Start < 5):
                            queryCover.append(bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
                            #queryCover.append(SEQ[ExtractStart: ExtractEnd])
                            if useBaseQuality:
                                qualCover.append(QUAL[ExtractStart: ExtractEnd])
                                #print(l[-2], bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
                        else:
                            queryPart.append(bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
                            #queryPart.append(SEQ[ExtractStart: ExtractEnd])
                            if useBaseQuality:
                                qualPart.append(QUAL[ExtractStart: ExtractEnd])
                                #print(l[-2], bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
                else:
                    if (spanS and End - refStart < flank / 2) or (spanE and POS - Start < flank / 2):
                        queryPart.append(bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
                        #queryPart.append(SEQ[ExtractStart: ExtractEnd])
                        if useBaseQuality:
                            qualPart.append(QUAL[ExtractStart: ExtractEnd])
                            #print(l[-2], bytes(SEQ[ExtractStart: ExtractEnd], 'utf-8'))
            cnt += 1   

    name = "RefSeq_" + "id_" +str(Start) + "_" + str(End) + "_" + "_".join(["%d" %(x.pos) for x in candi])
    target = str(ref[Start+1-rS:End+1-rS])

    if useAllReads:
        #return queryCover+queryPart, qualCover+qualPart, target, name
        return queryCover+queryPart, qualCover+qualPart, target, name, len(queryCover)
    else:
        return queryCover+queryPart if cnt_spanning < 10 else queryCover, \
        		qualCover+qualPart if cnt_spanning < 10 else queryCover, \
        		target, name

def check_SA_or_XA_tags(tag_str, XA_SA_tag_list):
    for tag in XA_SA_tag_list:
        return True if tag in tag_str else False

def number_of_mismatch(tag_list):
    for tag in tag_list:
        tg, _, nm = tag.split(':')
        if tg == "NM":
            return True if int(nm) > 5 else False
            break

    return False

def ExtractSeqAlignemnt(fin_bam, chrStart, chrEnd, chrName, minMQ, useBaseQuality, is_cram=False, ref_path=None):
    if chrStart != None and chrEnd != None:
        region_value = "{}:{}-{}".format(chrName, chrStart, chrEnd)
    else:
        region_value = str(chrName)
    flags_option = param.SAMTOOLS_VIEW_FILTER_FLAG
    ref_flag = "-T {}".format(ref_path) if is_cram else ''
    samtools_view_process = subprocess_popen(shlex.split("samtools view {} -F {} --min-MQ {} {} {}".format(ref_flag, flags_option, minMQ, fin_bam, region_value)))  # 2308  multiple threads -@ 4  is need ?

    mod = 150
    ReadTree = list()
    ReadCounter = defaultdict(int)
    for l in samtools_view_process.stdout:
        l = l.strip().split()
        #if check_SA_or_XA_tags("".join(l[11:]), ["SA:"]) and number_of_mismatch(l[11:]):
        #if check_SA_or_XA_tags("".join(l[11:]), ["SA:"]):
        #    continue
        CIGAR = l[5]
        refStart = int(l[3]) - 1
        refEnd = refStart

        ### we just process max_depth reads in one position
        ### in order to overcome the large memory and time 
        ### cost in repeat region
        #mod_tag = (refStart - chrStart) // mod
        #ReadCounter[mod_tag] += 1
        #if ReadCounter[mod_tag] > param.used_depth:
        #    print(refStart, chrStart, mod_tag, ReadCounter[mod_tag])
        #    continue

        advance = 0
        for m in str(CIGAR):
            if m.isdigit():
                advance = advance * 10 + int(m)
                continue
            if m == "M" or m == "=" or m == "X" or m == "D":
                refEnd += advance
            advance = 0
        
        qlen = (refEnd - refStart) // 2
        mod_tag = (refStart - chrStart + qlen) // mod
        ReadCounter[mod_tag] += 1
        if ReadCounter[mod_tag] > param.used_depth:
            continue

        seq = l[9].upper()
        
        if useBaseQuality:
            #read = [refStart, refEnd, seq, CIGAR, l[0], l[10]]
            read = [refStart, refEnd, seq, CIGAR, l[10]]
        else:
            #read = [refStart, refEnd, seq, CIGAR, l[0]]
            read = [refStart, refEnd, seq, CIGAR]

        ReadTree.append(read)

    samtools_view_process.stdout.close()
    samtools_view_process.wait()
    
    return sorted(ReadTree, key=lambda x: (x[0], x[1]))

    #return ReadTree

def meaningless_variant(ref, alt):
    if len(ref) > 1 and len(Counter(ref).most_common()) == 1:
        return True

    if len(alt) > 1 and len(Counter(alt).most_common()) == 1:
        return True

    return False

def vaild_haplotype_variants(varlist, reference_sequence, refStart):
    non_repetitive_position = defaultdict(int)
    for var in varlist:
        pos, ref, alt = var.split('_')
        if ref == alt: return False
        if meaningless_variant(ref, alt): return False
        if len(ref) != len(alt) and ref[0] != alt[0]: return False
        if ref[0] != reference_sequence[int(pos) - refStart]: return False
        if non_repetitive_position[pos] != 0: return False
        
        non_repetitive_position[pos] = 1

    return True 

def generate_intervals_from_library(hap_index_library, reference_sequence, refStart):
    wb_bg = hap_index_library.window_begin
    wb_ed = hap_index_library.window_end
    st = hap_index_library.region_st
    length = hap_index_library.region_length
    half_len = length // 2
    window_dict = defaultdict(Intervals)
    # print("window block number = %d" %(wb_ed-wb_bg))
    for wid in range(0, wb_ed-wb_bg):
        ed = st + length
        ref = reference_sequence[st - refStart:ed - refStart]
        key = st // half_len
        # print(key, st, ed - 1)
        hap_list, var_list = hl.load_hap_seq_and_var(hap_index_library.hap_index_loader, 
                                                     hap_index_library.hap_string_loader, 
                                                     ref, wid, st)
        value = Intervals(st, ed - 1, reference_sequence[st - refStart : ed - 1 - refStart])
        value.add_haplotypes_info_from_library(hap_list, var_list, reference_sequence, refStart)
        window_dict[key] = value

        st += half_len

    if DEBUG:
       print("hap info from library")
       for key, value in window_dict.items():
           print("window:", key, value.windowS, value.windowE)
           for k, hap in value.haplotypes.items():
               print(k)
               #print(hap.hapseq)
               #print(hap.varlist)

       print("hap info from library end!")

    return window_dict

def generate_intervals_from_ref(fp_fai, chrName, reference_sequence, refStart, refEnd, windowSize):
    window_dict = defaultdict(Intervals)
    halfW = windowSize // 2
    with open(fp_fai, 'r') as fai_fp:
        for row in fai_fp:
            columns = row.strip().split("\t")
            contig_name = columns[0]
            contig_length = int(columns[1])
            if contig_name != chrName:
                continue
            #region_start, region_end = 1 - halfW, 1
            region_start, region_end = 1 - windowSize, 1

            while region_end < contig_length:
                region_start += halfW
                region_end = region_start + windowSize - 1
                if region_end > contig_length:
                    region_end = contig_length

                if max(refStart, region_start) < min(refEnd, region_end):
                    key = region_start // halfW
                    value = Intervals(region_start, region_end, reference_sequence[region_start - refStart : region_end - refStart])
                    window_dict[key] = value
                    # print(key, region_start, region_end)
    
    return window_dict

def generate_hap_library_in_block(fp_library, chrID, refStart, refEnd):
    hap_index_loader, hap_string_loader, window_begin, window_end, region_st, region_length = hl.load_library(fp_library, chrID, refStart, refEnd)

    return Hap_library(hap_index_loader, hap_string_loader, window_begin, window_end, region_st, region_length)

def generate_intervals_instance(Cgenerator, window_dict, windowSize, sampleCnt):
    halfW = windowSize // 2; quarterW = windowSize // 4
    pre_key = None; first_interval = True
    for candidate in Cgenerator:
        new_window = False
        line = candidate.split('|')
        line0 = line[0].split('_')
        pos, refB = line0[-2:]
        ctgName = "_".join(line0[:-2])
        key = (int(pos) - quarterW) // halfW
        if key != pre_key: new_window = True
        if new_window :
            ## add previous window
            if first_interval:
                first_interval = False
            else:
                window_dict[pre_key].add_samples(sampleDict, sampleCnt)

            sampleDict = {}
            for sample_id in range(sampleCnt):
                sampleDict[sample_id] = sample_instance()

            pre_key = key

        for sample_id in range(sampleCnt):
            pileupInfo = line[sample_id + 1]
            if pileupInfo == "*": # missing genotype
                sampleDict[sample_id].add_missing(int(pos)) 
            elif pileupInfo != "#":
                pileupInfo = pileupInfo.split(' ')
                sampleDict[sample_id].add_candidate(candidate_instance(pos, refB, pileupInfo[0], pileupInfo[1], altinfo=pileupInfo[2:]))

    if pre_key is not None:          
        window_dict[pre_key].add_samples(sampleDict, sampleCnt)

def get_variants_covered_by_read(alignStart, alignEnd, varlist):
    # Q1: debug for key haplotype missing due to haplotypes with large deletions
    contact_var_keys = list()
    for var in varlist:
        pos, refB, altB = var.split('_')
        start = int(pos)
        flk = abs(len(refB) - len(altB))
        end = start + flk

        if start > alignStart and end < alignEnd:
            contact_var_keys.append(var)

    return "_".join(contact_var_keys)


def group_variant_by_distance(candidates_in_window, variant_group_distance=param.GROUP_OF_VARIANT):
    vid = 1
    str_region = list()
    variant_groups = list()
    variant_ids = [0]
    variantCnt = len(candidates_in_window)
    while vid < variantCnt:
        pos1 = candidates_in_window[vid].pos
        pos2 = candidates_in_window[vid-1].pos
        #typ1 = candidates_in_window[vid].canType
        #typ2 = candidates_in_window[vid-1].canType
        #if (pos1 - pos2 < variant_group_distance) or (typ2 == typ1 and typ2 == "STR"):
        if pos1 - pos2 <= variant_group_distance:
            vid += 1
            continue
        variant_ids.append(vid)
        variant_groups.append(variant_ids)
        variant_ids = [vid]
        vid += 1

    variant_ids.append(variantCnt)
    variant_groups.append(variant_ids)

    return variant_groups

def get_str_region(overlap_with_annotation):
    if len(overlap_with_annotation) > 0:
        st = list(overlap_with_annotation)[0]
        return [st.begin, st.end]
    
    return None

def group_variant_by_distance_with_repeat(candidates_in_window, repeatMask, variant_group_distance=param.GROUP_OF_VARIANT):
    str_region = list()
    candidate0 = candidates_in_window[0]
    canType = candidate0.canType
    if canType == "STR":
        str_region = get_str_region((repeatMask.at(candidate0.pos)))
    else:
        str_region = None
    
    vid = 1
    variant_groups = list()
    variant_ids = [0]
    variantCnt = len(candidates_in_window)
    while vid < variantCnt:
        sig = False
        pos1 = candidates_in_window[vid].pos
        pos2 = candidates_in_window[vid-1].pos
        typ1 = candidates_in_window[vid].canType

        if pos1 - pos2 <= variant_group_distance:
            vid += 1; sig = True
        else:
            if str_region is not None:
                if pos1 >= str_region[0] and pos1 <= str_region[1]:
                    vid += 1; sig = True 

        if typ1 == "STR":
            str_region = get_str_region((repeatMask.at(pos1)))

        if sig: continue

        variant_ids.append(vid)
        variant_groups.append(variant_ids)
        variant_ids = [vid]
        vid += 1

    variant_ids.append(variantCnt)
    variant_groups.append(variant_ids)

    return variant_groups

def number_of_allels(category):
    vt = category.keys()

def get_prior_on_each_allele(interval, sampleCnt, sample_id_dict, args):
    missing_in_sites = defaultdict(int)
    variants_across_sites = defaultdict(dict)
    prior_across_sites = defaultdict(int)
    for sample_id in range(sampleCnt):
        if (args.target_sample_id != -1 or args.target_sample_id_list != -1) and sample_id_dict[sample_id] == 0:
           continue
        sample_class = interval.get_sample_candidate(sample_id) 
        candidates_in_window = list(sample_class.candidates_in_window.values())
        for v in candidates_in_window:
            pos = v.pos; GT = v.genotype
            if GT == "0/0": continue
            var = v.refB + "_" + v.altinfo[0].altB + "_" + GT
            if var not in variants_across_sites[pos]:
                variants_across_sites[pos][var] = 0
            variants_across_sites[pos][var] += 1

        ## get missing count 
        for k, missing in sample_class.missings_in_window.items():
            missing_in_sites[k] += 1

    ### overview static and cal prior for each site on various genotype
    order_allele = defaultdict(int)
    for pos, variant_category in variants_across_sites.items():
        ## remove position with alleles number > 50
        #if 
        valuable_gt = sampleCnt - missing_in_sites[pos]
        for new_gt, gt_cnt in variant_category.items():
            k = str(pos) + "_" + new_gt
            prior_across_sites[k] = gt_cnt / valuable_gt

            k1 = "_".join(k.split('_')[0:-1])
            order_allele[k1] += gt_cnt

    if DEBUG:
        print("window:", interval.windowS, interval.windowE)
        for pos, variant_category in variants_across_sites.items():
            print(pos, variant_category)

        for v, cnt in order_allele.items():
            print(v, cnt)

    return order_allele, prior_across_sites

def revised_genotype_for_multip_allele(candidates_in_window, order_allele):
    allele_in_pos = defaultdict(list)
    for key, _ in candidates_in_window.items():
        pos, refB, altB = key.split("_")
        allele_in_pos[pos].append(refB+"_"+altB)

    allele_primary = defaultdict(bool)
    for pos, allele_list in allele_in_pos.items():
        if len(allele_list) == 2:
            k0 = pos+"_"+allele_list[0]
            k1 = pos+"_"+allele_list[1]
            if order_allele[k0] < order_allele[k1]:
                if candidates_in_window[k1].genotype == HETEALT_GENOTYPE:
                    allele_primary[k1] = True
            else:
                if candidates_in_window[k0].genotype == HETEALT_GENOTYPE:
                    allele_primary[k0] = True

    return allele_primary

def calculate_prior_and_refine_genotype(interval, sampleCnt, chrName, output_methods, sample_id_dict, args):
    ### step one: calculate the prior for each allele on each position
    order_allele, prior_across_sites = get_prior_on_each_allele(interval, sampleCnt, sample_id_dict, args)

    ### step two: re cal the post and GT
    variants_across_samples = defaultdict(set)
    for sample_id in range(sampleCnt):
        if (args.target_sample_id != -1 or args.target_sample_id_list != -1) and sample_id_dict[sample_id] == 0:
           continue
        sample_instance_in_interval = interval.get_sample_candidate(sample_id)
        candidates_in_window = sample_instance_in_interval.candidates_in_window
        candidates_size = len(candidates_in_window)
        if candidates_size == 0: continue

        ### revised_genotype for multiple allele
        allele_primary = revised_genotype_for_multip_allele(candidates_in_window, order_allele)
        #if DEBUG:
        #    if len(allele_primary) > 0:
        #        print("allele_primary:", sample_id)
        #        for v, bol in allele_primary.items():
        #            print(v, bol)

        for key, candidate in candidates_in_window.items():
            var = key + "_" + candidate.genotype
            prior = interval.prior_across_sites[var]

            if allele_primary[key]:
                candidate.genotype = "1/0"

            if candidate.genotype != HOMOREF_GENOTYPE:
                variants_across_samples[key].add(sample_id) 
            
    order_allele_list = sorted(order_allele.items(), key = lambda x:(int(x[0].split("_")[0]), -x[1]))
    #if DEBUG:
    #    print("order_allele_list = ", order_allele_list)

    joint_variant_integration_for_interval(interval, sampleCnt, variants_across_samples, order_allele_list, chrName, output_methods)

def joint_variant_integration_for_interval(interval, sampleCnt, variants_across_samples, order_allele_list, chrName, output_methods):
    KEYs = [k[0] for k in order_allele_list]
    for key in KEYs:
        vlist = list(variants_across_samples[key])
        all_var_sigs = defaultdict(list)
        all_info = list()
        position = key.split('_')[0]
        bools = list_contain_variant_or_not(vlist, sampleCnt)
        # print(key, bools)
        min_var_qual = 10000; refB = ""; altB = ""
        for sample_id, existance in enumerate(bools):
            sample_class = interval.get_sample_candidate(sample_id)
            if existance is True:
                candidate = sample_class.candidates_in_window[key]
                #refB = candidate.refB
                #altB = candidate.altinfo[0].altB
                #var_sig = "_".join([position, refB, altB])
                var_sig = key
                all_var_sigs[var_sig].append(sample_id)

                qual_score = candidate.variant_quality
                min_var_qual = min_var_qual if min_var_qual < qual_score else qual_score
                # filtration_value = '.'
                # information_string = '.'
                # genotype_score = candidate.genotype_quality
                # read_depth = candidate.readC
                # allele_depth = str(candidate.refC) + "," + str(candidate.altinfo[0].altC)
                # PLs = ",".join([str(phred) for phred in candidate.phred_scaled_genotype_likelihoods])
                # genotype_info = "%s:%d:%d:%s" % (genotype_string, genotype_score, read_depth, allele_depth)
                genotype_string = candidate.genotype
                genotype_info = "%s" % (genotype_string)

                all_info.append(genotype_info)
            else:
                missing = sample_class.missings_in_window[int(position)]
                if missing is True:
                    genotype_string = MISSING_GENOTYPE
                else:
                    genotype_string = HOMOREF_GENOTYPE

                all_info.append(genotype_string)

        for var_sig, var_in_samples in all_var_sigs.items():
            refB, altB = var_sig.split('_')[1:]

            qual_score = min_var_qual
            filtration_value = 'PASS'
            information_string = '.'

            genotype_string = get_genotype_string(var_in_samples, all_info)

            output_methods.output("%s\t%d\t.\t%s\t%s\t%.1f\t%s\t%s\tGT\t%s" % (
                    chrName,
                    int(position),
                    refB,
                    altB,
                    qual_score,
                    filtration_value,
                    information_string,
                    "\t".join(genotype_string)))
 
def get_existing_hap_ids(window_dict):
    existing_hap_ids = defaultdict(int)
    for key, interval in window_dict.items():
        hap_ids = defaultdict(int)
        for ids in interval.haplotypes.keys():
            hap_ids[ids] = 1

        existing_hap_ids[key] = hap_ids

    return existing_hap_ids

def generate_consensus(query, minCNT):
    if DEBUG:
        print("query Count = ", len(query))            
        for i in range(len(query)):
            print("query " + str(i) + ":" + query[i].decode())

    if len(query) < minCNT: return [] 

    if DEBUG: print("Assembly module")
    rdl = [len(s) for s in query]
    minW = min(rdl) - 5; maxW = max(rdl) + 5
    minW = minW if minW < 31 else 31
    maxW = maxW if maxW < 76 else 76 
    if DEBUG: print("minW = %d, maxW = %d" %(minW, maxW))
    res = mantaAss(query, minW, maxW, 2)
    
    if DEBUG: print(res)

    return [bytes.decode(c) for c in res[1]]

def get_non_redundant_haps_in_region(haplotypes, vStart, vEnd):
    non_redundant_haps = defaultdict(int)
    target_haps = list()
    for hap_id, hap in haplotypes.items():
        concat_var_keys = get_variants_covered_by_read(vStart, vEnd, hap.varlist)
        if non_redundant_haps[concat_var_keys] == 0:
            non_redundant_haps[concat_var_keys] = 1
            target_haps.append(hap_id)

    return target_haps

def get_flanking_for_STR_and_Homopolymers(repeatMask, candidates_in_window, vStart, vEnd, max_flank=param.MAX_FLANK_FOR_REPEAT_ASSEMBLY):
    Start = vStart; End = vEnd; is_homo = False; is_STR = False
    for candidate in candidates_in_window:
        if candidate.canType != "STR": continue
        is_STR = True
        overlap_with_annotation = list(repeatMask.at(candidate.pos))
        for ol in overlap_with_annotation:
            Start = min(Start, ol.begin)
            End = max(End, ol.end)
            is_homo = is_homo or ol.data
    
            if DEBUG:
                print("STR:", ol.begin, ol.end)
    
    cf = 7
    Start = max(Start-cf, candidates_in_window[0].pos - max_flank)
    End = min(End+cf, candidates_in_window[-1].pos + max_flank)

    return Start, End, is_homo, is_STR

def non_gap_alignment_for_complex_region(ReadTree, haplotypes_in_interval, windowS, windowE, candidates_in_window, refSeq, refStart, minCNT, chrStart, chrEnd, repeatMask):
    ## group variants
    varList = list()
    global time_search_query
    if repeatMask is None:
        variant_groups = group_variant_by_distance(candidates_in_window)
    else:
        #variant_groups = group_variant_by_distance(candidates_in_window)
        variant_groups = group_variant_by_distance_with_repeat(candidates_in_window, repeatMask)

    if DEBUG: print("variant group:", variant_groups)
    for sid, eid in variant_groups:
        if DEBUG: print("now group:", sid, eid)
        if eid - sid > 15: continue
        inner_ifindel, inner_max_del_length = max_indel_length(candidates_in_window[sid:eid])
        vStart = candidates_in_window[sid].pos - param.NON_GAP_FLANK
        vEnd = candidates_in_window[eid - 1].pos + param.NON_GAP_FLANK + inner_max_del_length
        if DEBUG:
            print("vStart = %d, vEnd = %d, inner_max_del_length = %d" %(vStart, vEnd, inner_max_del_length))
        is_homo = False; is_STR = False
        t_search = time()
        if repeatMask is not None:
            vStart, vEnd, is_homo, is_STR = get_flanking_for_STR_and_Homopolymers(repeatMask, candidates_in_window[sid:eid], vStart, vEnd)  

        vStart = max(vStart, windowS) + 2
        vEnd = min(vEnd, windowE) - 2

        queries = get_queries_linear(ReadTree, vStart, vEnd)
        time_search_query += time() - t_search

        target_haps = get_non_redundant_haps_in_region(haplotypes_in_interval, vStart, vEnd)
        
        if DEBUG:
            print("vStart = %d, vEnd = %d" %(vStart, vEnd))
            thaps = list()
            for hapid in target_haps:
                if_in_index = haplotypes_in_interval[hapid].from_index
                hap_id = hapid+"_"+str(if_in_index)
                thaps.append(hap_id)
            print("target_haps:", thaps)
            print("ReadTree count = ", len(ReadTree))
            print("target alignment count = ",  len(queries))
        
        var = work_by_group_of_variants(queries, haplotypes_in_interval,
                target_haps, windowS, windowE, candidates_in_window[sid:eid],
                                        refSeq, refStart,
                                        minCNT, vStart, vEnd, chrStart, chrEnd, is_homo, is_STR)
        if var is not None:
            varList.append(var)

    return varList

def work_by_group_of_variants(queries, haplotypes_in_interval, target_haps, 
                            windowS, windowE, candidates_in_window, refSeq, refStart, 
                            minCNT, vStart, vEnd, chrStart, chrEnd, is_homo, is_STR):
    # generate conseusnsu from reads using assembly
    global time_local_seq
    global time_consensus
    global time_nogap
    global time_bys
    useBaseQuality = True; useAllReads = True
    
    t_local = time()
    query, qual, target, name, coverCnt = getLocalSeq(refSeq, refStart, queries,
                                        candidates_in_window, vStart, vEnd, 
                                        useBaseQuality, useAllReads, param.NON_GAP_FLANK)
    time_local_seq += time() - t_local
    
    if len(query) < minCNT: return None

    t_consensus = time()
    consensusList = generate_consensus(query, minCNT)
    time_consensus += time() - t_consensus

    if DEBUG:
        print("consensus from assembly")
        for cons in consensusList:
            print(cons)
    is_STR = False 
    if is_STR: # construct haplotypes according to the variant candidates
        # collect indels in this group as format[[(postion, vtype, alternative)], []]
        local_indels = list() 
        for candidate in candidates_in_window:
            if candidate.canType != "STR": continue
            for alt in candidate.altinfo:
                if DEBUG: print(candidate.refB, alt.altB, alt.varT)
                if alt.varT == 'I':
                    local_indels.append((candidate.pos-vStart, alt.varT, alt.altB[1:]))
                elif alt.varT == 'D':
                    local_indels.append((candidate.pos-vStart, alt.varT, len(alt.altB)-1))

        consensusList1 = generate_haplotypes(target, local_indels)
        if DEBUG:
            print("consensus from reconstruction")
            for cons in consensusList1:
                print(cons)
        # add contigs from reconstruction to the all consensus list
        consensusList.extend([c for c in consensusList1 if c not in consensusList])
            
    if DEBUG:
        print("final available consensus:")
        for cons in consensusList:
            print(cons)

    target_haps_seq = get_regional_hapseq(haplotypes_in_interval, target_haps, candidates_in_window, 
            windowS, vStart, vEnd, consensusList, target, refSeq, refStart, name)
    if DEBUG:
        print("target hap seqs:")
        for target_hap in target_haps_seq:
            print(target_hap, target_haps_seq[target_hap])

    if len(target_haps_seq) == 1 and list(target_haps_seq.keys())[0] == '':
        return None

    Haps_with_reads = defaultdict(dict)
    optimal_haps = defaultdict(list)
    non_aligned_read = list()
    t_nogap = time()

    for read_id, rdseq in enumerate(query):
        if DEBUG: print("no gap alignment for read -----------------------------", read_id)
        if read_id > param.max_depth: break
        rdseq = bytes.decode(rdseq)
        best_hap_id, best_align = get_best_align_on_read_and_haps(target_haps_seq, rdseq, Haps_with_reads, read_id)
        
        if best_hap_id is not None:
            optimal_haps[best_hap_id].append((read_id, best_align))
        else:
            non_aligned_read.append(read_id)
    time_nogap += time() - t_nogap

    if DEBUG:
        for hap_id in optimal_haps.keys():
            print("hapid = ", hap_id)
            for rid, align in optimal_haps[hap_id]:
                print("({} {})".format(rid, align['editDistance']), end='\t')
            print()
        print("non aligned read:", non_aligned_read)

    candidate_haplotype, problematic_haplotype = choose_the_problematic_haplotype(optimal_haps)
    if DEBUG:
        print("candidate_haplotype:", candidate_haplotype)
        print("problematic_halotype:", problematic_haplotype)
    if len(candidate_haplotype) == 0: return None
    realign_reads_in_problematic_hap_to_candidate_hap(problematic_haplotype, candidate_haplotype, 
                                                    Haps_with_reads, optimal_haps, non_aligned_read)

    if DEBUG:
        print("after realign ----")
        for hap_id in candidate_haplotype:
            print("hapid = ", hap_id)
            for rid, align in optimal_haps[hap_id]:
                print("({} {})".format(rid, align['editDistance']), end='\t')
            print()
    
    t_bys = time()
    tStart = candidates_in_window[0].pos - param.GROUP_OF_VARIANT
    tEnd = candidates_in_window[-1].pos + param.GROUP_OF_VARIANT
    quater = (windowE - windowS + 1) // 4
    tStart = max(tStart, windowS + quater - 1)  # why - 1
    tEnd = min(tEnd, windowE - quater)
    if DEBUG:
        print("tStart = {}, tEnd = {}, vStart = {}, vEnd = {}, windowS = {}, windowE = {}, quater = {}".format(tStart, tEnd, vStart, vEnd, windowS, windowE, quater))
    res_for_each_candidate = assign_likelihood_for_each_candidate(target_haps_seq, optimal_haps, candidate_haplotype, qual, query, vStart, tStart, tEnd)
    
    time_bys += time() - t_bys
    if DEBUG: print("res_for_each_candidate:", res_for_each_candidate)
     
    return res_for_each_candidate 

def detect_candidates_for_complex_region(window_dict, existing_hap_ids, P_ERROR,
                                        reference_sequence, refStart, sample_id,
                                        chrName, chrStart, chrEnd, vSize, 
                                        flanking, minCNT, maxAssemblyCount, repeatMask, h5_file):
    ## travel the windows second round for complex region and resolve candidates
    t_s = time()
    valid_interval_count = 0
    global time_search_query
    global time_local_seq
    global time_consensus
    global time_nogap
    global time_bys
    time_search_query = 0
    time_local_seq = 0
    time_consensus = 0
    time_nogap = 0
    time_bys = 0
    h5_support = True if h5_file is not None else False

    window_as_complex = [key for key in window_dict.keys() if len(window_dict[key].candidate_in_samples) > 0 and not window_dict[key].get_sample_candidate(sample_id).easy_region]

    if h5_support and len(window_as_complex) > 0: 
        alignmentList = read_from_h5(h5_file, str(sample_id))
        #for ali in alignmentList:
        #    print(ali)
        reads_list = [[x[0], x[1]] for x in alignmentList]
        queries_list = [[window_dict[key].windowS + vSize - 5, window_dict[key].windowE - vSize + 5] for key in window_as_complex]

        overlap_dict = scan_the_overlaps(queries_list, reads_list)

    for wid, key in enumerate(window_as_complex):
        interval = window_dict[key]
        sample_class = interval.get_sample_candidate(sample_id)
        if len(interval.candidate_in_samples) == 0: continue
        if h5_support:
            ReadTree = [alignmentList[read_id] for read_id in overlap_dict[wid]]
        else:
            ReadTree = sample_class.ReadTree

        if len(ReadTree) == 0: 
            sample_class.setVariantsForLC(interval, [], P_ERROR)
            continue
    
        candidates_in_window = list(sample_class.candidates_in_window.values())
        windowS = interval.windowS; windowE = interval.windowE
        hap_ids = existing_hap_ids[key]

        if DEBUG:
            print("now analysis: windowS = %d, windowE = %d" %(windowS, windowE))
            print("target haplotypes:", interval.haplotypes.keys())
            for can in candidates_in_window:
                print("candidate:", can.pos, can.refB, can.altinfo[0].altB, can.refC, can.altinfo[0].altC, can.canType)

        ### complex region
        ### first non-gap alignment between reads and haplotypes
        valid_interval_count += 1
        varList = non_gap_alignment_for_complex_region(ReadTree, 
                                                    interval.haplotypes,
                                                    windowS, windowE,
                                                    candidates_in_window, 
                                                    reference_sequence, refStart, 
                                                    minCNT, chrStart, chrEnd, repeatMask)
        
        if DEBUG: 
            print("final VarList:")
            for var in varList: print(var)

        sample_class.setVariantsForLC(interval, varList, P_ERROR)

    if LOGGING:
        logging.info("Process 2nd round of sample %d in %.2f seconds (%d intervals, %.2f, %.2f, %.2f, %.2f)" %(sample_id, time() - t_s, valid_interval_count, time_local_seq, time_consensus, time_nogap, time_bys))

def cal_overlap_len(s1,e1,s2,e2):
    maxS = max(s1,s2)
    minE = min(e1,e2)

    return minE - maxS

def generate_haplotype_for_easy_region(window_dict, existing_hap_ids, fin_bam, P_ERROR,
                                      reference_sequence, refStart, sample_id,
                                      chrName, chrStart, chrEnd, minMQ, vSize, library_supported, 
                                      is_cram, ref_path, h5_file):
    t_s = time()
    
    density_threshold = 3
    window_as_complex = list()
    window_as_easy = list()
    t_interval = time()
    ## travel the windows first round for easy region and collect new haplotypes
    for key, interval in window_dict.items():
        if len(interval.candidate_in_samples) == 0: continue
        windowS = interval.windowS; windowE = interval.windowE
        # get the candidates in the window for target sample with sample_id
        sample_class = interval.get_sample_candidate(sample_id) 
        candidates_in_window = list(sample_class.candidates_in_window.values())
        candidates_size = len(candidates_in_window)
        if candidates_size == 0: continue
        
        onlyHC = sample_class.onlyContainHC()
        if onlyHC: sample_class.setVariantsForHC(interval, P_ERROR)

        is_complex = is_complex_region(candidates_in_window, onlyHC, density_threshold)
        if DEBUG:
            print("key = %d, windowS = %d, windowE = %d" %(key, windowS, windowE))
            print(is_complex)
         
        if is_complex: 
            sample_class.easy_region = False
            window_as_complex.append(key)
        else:
            ### easy region, get haplotype list for each candidate, and get the overlapping
            if library_supported:
                is_exist = exist_candidate_not_in_haplotype_index(interval, candidates_in_window)
                if is_exist: window_as_easy.append(key)
            else:
                window_as_easy.append(key)
    time_interval = time() - t_interval
    #print(key, len(window_as_complex), len(window_as_easy))

    if len(window_as_easy) == 0 and len(window_as_complex) == 0:
        logging.info("Process 1st round of sample %d in %.2f seconds" %(sample_id, time() - t_s))
        
        return 0 

    t_load = time()
    ReadTree = ExtractSeqAlignemnt(fin_bam, chrStart, chrEnd, chrName, minMQ, True, is_cram=is_cram, ref_path=ref_path)
    time_load_alignment = time() - t_load
    #if LOGGING: logging.info("ReadTree len = %d" %(len(ReadTree)))

    ### store all read alignment overlapping the interval to the memory for complex region
    reads_list = [[read[0], read[1]] for read in ReadTree]
    if DEBUG: print("total reads count in all the intervals:", len(reads_list))

    ###get queries for easy region
    time_easy = time()
    queries_list = list()
    if len(window_as_easy) > 0:
        if DEBUG: print("get queries for easy region to create new haplotype")
        for key in window_as_easy:
            interval = window_dict[key]
            candidates_in_window = list(interval.get_sample_candidate(sample_id).candidates_in_window.values())
            Start = candidates_in_window[0].pos
            End = candidates_in_window[-1].pos+1
            queries_list.append([Start, End])

        overlap_dict = scan_the_overlaps(queries_list, reads_list)

        for win_ids, read_ids_list in overlap_dict.items():
            key = window_as_easy[win_ids]
            interval = window_dict[key]
            sample_class = interval.get_sample_candidate(sample_id)
            queries = [ReadTree[read_id] for read_id in read_ids_list]
            ## create new haplotype
            sample_class.setHaplotypeForHC(queries, reference_sequence, refStart, interval.windowS, interval.windowE, existing_hap_ids[key])
            # add the new haplotype to the interval instance
            #interval.add_haplotypes_info_from_sample(sample_class)
            for hap in sample_class.hapList:
                hap_id = "_".join(hap.varlist)
                existing_hap_ids[key][hap_id] == 1
    time_easy = time() - time_easy

    time_complex = time()
    ###get queries for complex region
    queries_list = list()
    if len(window_as_complex) > 0:
        if DEBUG: print("get queries for complex region to detect variant")
        for key in window_as_complex:
            interval = window_dict[key]
            windowS = interval.windowS; windowE = interval.windowE
            queries_list.append([windowS + vSize - 5, windowE - vSize + 5])
        
        realcnt = 0
        overlap_dict = scan_the_overlaps(queries_list, reads_list)
        if h5_file is not None:
            read_ids_list = list(overlap_dict.values())
            union_list = sorted(set().union(*read_ids_list))
            realcnt += len(union_list)
            queries = [ReadTree[read_id] for read_id in union_list]
            write_to_h5(queries, h5_file, str(sample_id))
        else:
            for win_ids, read_ids_list in overlap_dict.items():
                #print(win_ids, read_ids_list)
                interval = window_dict[window_as_complex[win_ids]]
                sample_class = interval.get_sample_candidate(sample_id)
                realcnt += len(read_ids_list)
                sample_class.ReadTree.extend([ReadTree[read_id] for read_id in read_ids_list])

        #if LOGGING: logging.info("realcnt = %d" %(realcnt))
    time_complex = time() - time_complex

    if LOGGING:
        logging.info("Process 1st round of sample %d in %.2f seconds (Load time %.2f, %.2f, %.2f, %.2f)" %(sample_id, time() - t_s, time_load_alignment, time_interval, time_easy, time_complex))

    ReadTree = None

    return 0

def list_contain_variant_or_not(sample_id_list, sampleCnt):
    bools = [False for i in range(sampleCnt)]
    for sample_id in sample_id_list:
        bools[sample_id] = True

    return bools

def map_fun(x, y):
    if not y:
        return x if x == MISSING_GENOTYPE else HOMOREF_GENOTYPE

    return x

def get_genotype_string(var_in_samples, all_info):
    sample_list = [False for i in range(len(all_info))]
    for sid in var_in_samples:
        sample_list[sid] = True 

    return map(map_fun, all_info, sample_list)

def parse_target_sample_id(target_sample_id, isList = False):
    sample_id_dict = defaultdict(int)
    if not isList:
        samples = target_sample_id.split(',')
        for i in samples:
            sample_id_dict[int(i)] = 1
    else:
        with open(target_sample_id, 'r') as f:
            for line in f:
                sample_id_dict[int(line.strip())] = 1

    return sample_id_dict

def main_ctrl(args):
    fin_can = args.fin_can
    windowSize = args.windowSize
    bamList = args.fin_bam_list
    fin_ref = args.fin_ref
    minMQ = args.minMQ
    chrName = args.chrName
    chrStart = args.chrStart
    chrEnd = args.chrEnd
    minCNT = args.minCNT
    flanking = args.flanking
    maxAssemblyCount = args.maxAssemblyCount
    fin_library = args.fin_library
    output_file_path = args.fout_vcf
    library_supported = False if fin_library is None else True
    fin_repeat = args.fin_repeat is not None
    h5_support = args.h5_support
    is_cram = args.is_cram
    vSize = windowSize // 4

    if LOGGING: logging.info("Now begin joint variant calling")

    time_generate_intervals_instance = 0
    ts = time()

    Contig_dict = get_contig_length(fin_ref + ".fai")    
    # init values for refStart and refEnd
    if args.target != -1:
        chrStart = args.target - 100
        chrEnd = args.target + 100
    is_range_given = chrStart is not None and chrEnd is not None
    expandRegion = param.expandRegion_L if args.long_reads else param.expandRegion
    refStart, refEnd = reset_Start_End(chrStart, chrEnd, Contig_dict[chrName], expandRegion, is_range_given)
    P_ERROR = {"I":args.perror_for_indel, "D":args.perror_for_indel, "S":args.perror_for_snp}

    # extract reference sequence and candidate site in [refStart, refEnd]
    reference_sequence = get_reference_sequence(fin_ref, chrName, refStart, refEnd)
    if library_supported:
        t_s = time()
        chrID = chrName_to_chrID(chrName)
        st = chrStart - windowSize // 2
        st = 1 if st < 1 else st
        ed = chrEnd + windowSize // 2
        hap_index_library = generate_hap_library_in_block(fin_library, chrID, st, ed)
        if LOGGING: logging.info("Load haplotype index from %s:%d-%d in %.2f seconds" %(chrName, chrStart, chrEnd, time()-t_s))

    if h5_support:
        if args.h5_path is None:
            h5_path = os.path.dirname(os.path.abspath(__file__)) + "/" + "_".join([chrName, str(chrStart), str(chrEnd)]) + ".h5"
        else:
            h5_path = args.h5_path + "/" + "_".join([chrName, str(chrStart), str(chrEnd)]) + ".h5"

        if os.path.exists(h5_path): os.remove(h5_path)
        h5_file = create_h5_file(h5_path, 'w')
    else:
        h5_file = None
    
    if library_supported:
        window_dict = generate_intervals_from_library(hap_index_library, reference_sequence, refStart)
    else:
        window_dict = generate_intervals_from_ref(fin_ref + ".fai", chrName, reference_sequence, refStart, refEnd, windowSize)
    
    if fin_repeat:
        repeatMask = get_repeat_region(args.fin_repeat, chrName, chrStart, chrEnd, reference_sequence, refStart, parser_homo=True)
    else:
        repeatMask = None

    if fin_can != "PIPE": fin_can = CheckFileExist(fin_can) 

    Cgenerator = candidate_generator(fin_can, is_range_given, chrStart, chrEnd)

    if args.fin_bam is not None:
        bam_file_path = [os.path.expanduser(args.fin_bam)]
        sample_name_list = [args.fin_sname if args.fin_sname is not None else "sample"]
        sampleCnt = 1
    else:
        sampleCnt, bam_file_path, sample_name_list = get_sample_count(bamList)

    t_s = time()
    generate_intervals_instance(Cgenerator, window_dict, windowSize, sampleCnt)
    time_generate_intervals_instance += time() - t_s

    if LOGGING: logging.info("Load/create interval instances in %.2f seconds" %(time_generate_intervals_instance))
    if LOGGING: logging.info("Initialization time in %.2f seconds" %(time() - ts))

    ## first round: generate haplotypes in intervals.
    ## For HC, using supporting reads method; 
    ## For LC, using assembly method
    step_1_ts = time()
    existing_hap_ids = get_existing_hap_ids(window_dict)
    ReadTree_all_sample = list()
    if args.target_sample_id != -1:
        sample_id_dict = parse_target_sample_id(args.target_sample_id)
    elif args.target_sample_id_list != -1:
        sample_id_dict = parse_target_sample_id(args.target_sample_id_list, isList=True)

    ## first-pass haplotype generation for easy region
    if LOGGING: logging.info("Step 1: High confidence variant calls and haplotypes generation for easy region")
    for sample_id in range(sampleCnt):
        if (args.target_sample_id != -1 or args.target_sample_id_list != -1) and sample_id_dict[sample_id] == 0:
           continue
        fin_bam = bam_file_path[sample_id]
        if DEBUG:
            print("In easy region, sample name is %s (sample_id=%d) now" %(sample_name_list[sample_id], sample_id))
        r = generate_haplotype_for_easy_region(window_dict, existing_hap_ids, fin_bam, P_ERROR,
                                      reference_sequence, refStart, sample_id,
                                      chrName, chrStart, chrEnd, minMQ, vSize, library_supported, 
                                      is_cram, fin_ref,  h5_file)

    if h5_support: close_h5_file(h5_file)
    if LOGGING: logging.info("Finish step 1 in %.2f seconds" %(time() - step_1_ts))

    #exit()

    if DEBUG:
        print("interval hap infos before step1")
        for key, value in window_dict.items():
            print("window:", key, value.windowS, value.windowE)
            for k, hap in value.haplotypes.items():
                print(k, hap.from_index)

    ## add the new haplotypes to index
    for key, interval in window_dict.items():
        if len(interval.candidate_in_samples) == 0: continue
        for sample_id in range(sampleCnt):
            sample_class = interval.get_sample_candidate(sample_id)
            if len(sample_class.candidates_in_window) == 0: continue
            interval.add_haplotypes_info_from_sample(sample_class)
    if LOGGING: logging.info("Step 2: add new haplotypes generated in easy region to the index")

    if DEBUG:
        print("interval infos after step1")
        for key, value in window_dict.items():
            print("window:", key, value.windowS, value.windowE)
            for k, hap in value.haplotypes.items():
                print(k, hap.from_index)

    ## second-pass candidate detection for complex region
    t_s = time()
    h5_file = create_h5_file(h5_path, 'r') if h5_support else None 
    if LOGGING: logging.info("Step 3: Low quality variant calls for complex region")
    for sample_id in range(sampleCnt):
        if (args.target_sample_id != -1 or args.target_sample_id_list != -1) and sample_id_dict[sample_id] == 0:
           continue
        if DEBUG:
            print("In complex region, sample name is %s (sample_id=%d) now" %(sample_name_list[sample_id], sample_id))
        detect_candidates_for_complex_region(window_dict, existing_hap_ids, P_ERROR,
                                            reference_sequence, refStart, sample_id,
                                            chrName, chrStart, chrEnd, vSize,
                                            flanking, minCNT, maxAssemblyCount, repeatMask, h5_file)

    if LOGGING: logging.info("Finish step 3 in %.2f seconds" %(time() - t_s))

    if h5_support: 
        close_h5_file(h5_file)
        os.remove(h5_path)
    #os.remove(fin_can)

    output_methods = output_methods_from(sample_name_list, fin_ref, output_file_path)
    output_methods.gen_output_file()
    output_methods.output_header()

    for key, interval in window_dict.items():
        if len(interval.candidate_in_samples) == 0: continue
        if args.target_sample_id == -1 and args.target_sample_id_list == -1:
            sample_id_dict = None
        calculate_prior_and_refine_genotype(interval, sampleCnt, chrName, output_methods, sample_id_dict, args)
    
    if LOGGING: logging.info("Step 4: calculate the prior probability and output alleles")
    
def run():
    parser = argparse.ArgumentParser(description="Local Haplotype construction")
    parser.add_argument("--fin_bam_list", type=str, default=None,
                        help="List of sorted BAMs for joint calling, one of [--fin_bam_list, --fin_bam] is required, default: %(default)s")

    parser.add_argument("--fin_bam", type=str, default=None,
                        help="Run variant calling for single sample, one of [fin_bam_list, --fin_bam] is required, default: %(default)s")

    parser.add_argument("--fin_sname", type=str, default=None,
                        help="The sample's name when --fin_bam was set, default: %(default)s")

    parser.add_argument("--is_cram", action='store_true', default=False,
                        help="The input alignment file is in CRAM format")

    parser.add_argument("--fin_ref", type=str, default="ref.fa", required=True,
                        help="Reference fasta input, default: %(default)s")

    parser.add_argument("--fin_can", type=str, default="PIPE", required=True,
                        help="Candidate generated by module_1_ExtractVariantCandidate.py, default: %(default)s")

    parser.add_argument("--h5_support", action='store_true', default=False,
                        help="Store the temporary alignments used for complex region variant calling using h5py")
    
    parser.add_argument("--h5_path", type=str, default=None,
                        help="The temporary directory for the h5py intermediate file, default: %(default)s")

    parser.add_argument("--fout_vcf", type=str, default="joint.vcf",
                        help="VCF output filename, default: %(default)s")

    parser.add_argument("--fin_library", type=str, default=None,
                        help="Haplotypes index library path, default: %(default)s")

    parser.add_argument("--fin_repeat", type=str, default=None,
                        help="Short tandem repeat and homopolymer intervals, default: %(default)s")

    parser.add_argument("--windowSize", type=int, default=param.windowSize,
                        help="Window size for haplotype generation, default: %(default)s")

    parser.add_argument("--chrName", type=str, default=None, required=True,
                        help="The name of reference to be processed, default: %(default)s")
   
    parser.add_argument("--chrStart", type=int, default=None,
                        help="The 1-based starting positions of the reference to be processed")
    
    parser.add_argument("--chrEnd", type=int, default=None,
                        help="The inclusive ending positions of the reference to be processed")
    
    parser.add_argument("--perror_for_snp", type=float, default=param.perror_for_snp,
                        help="P-error is the probability of observing a heterozygote SNP, default:%(default)f")
    
    parser.add_argument("--perror_for_indel", type=float, default=param.perror_for_indel,
                        help="P-error is the probability of observing a heterozygote indel, default:%(default)f")

    parser.add_argument("--minMQ", type=int, default=param.minMQ,
                        help="Minimum Mapping Quality. Mapping quality lower than the setting will be filtered, default:%(default)d")
    
    parser.add_argument("--minCNT", type=int, default=param.minCNT,
                        help="Minimum read counts required to call a variant, default:%(default)d")
    
    parser.add_argument("--flanking", type=int, default=param.flanking,
                        help="Flanking base pairs around variant site, default: %(default)d")

    parser.add_argument("--maxAssemblyCount", type=int, default=param.maxAssemblyCount,
                        help="The maximal number of assembled contigs for local assembly, default:%(default)d")

    parser.add_argument('-x', "--mismatch", type=int, default=4,
                        help="Mismatch penalty. default: %(default)d")
   
    parser.add_argument('-d', "--mismatch2", type=int, default=6,
                        help="Mismatch penalty. default: %(default)d")
    
    parser.add_argument("--target", type=int, default=-1,
                        help=". default: %(default)d")

    parser.add_argument("--target_sample_id", type=str, default=-1,
                        help=". default: %(default)s")

    parser.add_argument("--target_sample_id_list", type=str, default=-1,
                        help=". default: %(default)s")

    parser.add_argument("--debug", action='store_true', default=False,
                        help="For debuging")

    parser.add_argument("--logging", action='store_true', default=False,
                        help="For logging information")
    
    parser.add_argument("--long_reads", action='store_true', default=False, 
                        help="The running sample is sequenced by long sequencing technologies")


    args = parser.parse_args()    
    
    if len(sys.argv[1:]) == 0:
        parser.print_help()
        sys.exit(1)

    setup_logging()

    global DEBUG
    global LOGGING
    
    DEBUG = args.debug
    LOGGING = args.logging

    main_ctrl(args)

    #logging.info("[localMSA] Finish region (%s:%d-%d) in %.2f seconds" %(args.chrName, args.chrStart, args.chrEnd, t_e - t_s))

if __name__ == "__main__":
    run()
