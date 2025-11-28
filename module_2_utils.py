#!/usr/bin/env python
# coding=utf-8

import parameters as param
import edlib
import re
import numpy as np
from collections import defaultdict
from functools import reduce
from math_func import *
import config
from ksw2_module import ksw2_aligner

DEBUG = config.DEBUG 

base2ACGT = dict(zip(
        "ACGTURYSWKMBDHVN",
        ("A", "C", "G", "T", "T", "A", "C", "C", "A", "G", "A", "C", "A", "A", "A", "A")
    ))
baseto2bit = {'A': '00', 'C': '01', 'G': '10', 'T': '11', 'N':'00'}
bit2base = {'00':'A', '01':'C', '10':'G', '11':'T'}

def dna_to_2bit(dna_string):
    return ''.join([baseto2bit[base] for base in dna_string])

def two_bit_string_to_numpy_array(two_bit_string):
    # 我们将每8位（4个碱基）转换为一个字节（一个numpy的uint8类型）
    byte_string = [int(two_bit_string[i:i+8], 2) for i in range(0, len(two_bit_string), 8)]
    return np.array(byte_string, dtype=np.uint8)

def numpy_array_to_two_bit_string(numpy_array):
    # 将numpy uint8 数组转换为2-bit字符串
    return ''.join([f'{byte:08b}' for byte in numpy_array])

def two_bit_to_dna(two_bit_string):
    return ''.join([bit2base[two_bit_string[i:i+2]] for i in range(0, len(two_bit_string), 2)])

def quality_to_numpy(quality_string):
    return np.array([ord(q) for q in quality_string], dtype=np.uint8)

def numpy_to_quality(numpy_array):
    return ''.join([chr(q) for q in quality_array])

def evc_base_from(base):
    return base if base == "N" else base2ACGT[base]

def getExactMatch(Cigars, target, query, start):
    Ts = start; Qs = 0
    newCigar = ''
    advance = 0
    for op in Cigars:
        if op.isdigit():
            advance = advance * 10 + int(op)
            continue
        if op == "D":
            Ts += advance
            newCigar += (str(advance)+op)
        elif op == "I" or op =="S":
            Qs += advance
            newCigar += (str(advance)+op)
        elif op == "M":
            tM = 0; tX = 0
            for i in range(advance):
                if target[Ts+i] == query[Qs+i]:
                    if tX > 0: newCigar += (str(tX)+"X"); tX = 0
                    tM += 1
                else:
                    if tM > 0: newCigar += (str(tM)+"="); tM = 0
                    tX += 1

            newCigar += (str(tM)+"=") if tM > 0 else (str(tX)+"X")
            
            Ts += advance; Qs += advance
        advance = 0
    return newCigar

def haveMatch(pos, IndelCan, thre):
    sig = False
    for i in IndelCan:
        r = int(i)
        if abs(pos - r) < thre:
            return True

def haveMatch_strict(pos, IndelCan):
    sig = False
    for i in IndelCan:
        r = int(i)
        if pos == r:
            return True

def makeCalls(alignment, refSeq, refStart, RNAME, consensus):
    quePos = 0; refPos = int(RNAME[2])
    Candidates = list()
    var_tags_for_coordinate_transform = list()
    first_op = True

    IndelCan = RNAME[4:]
    LL = len(IndelCan); idx = 0
    CIGAR = alignment[1]; op_l = 0
    for m in str(CIGAR)[:-1]:
        if m.isdigit():
            op_l = op_l * 10 + int(m)
            continue
        if m == "S":
            quePos += op_l
        elif m == "=": # M, X, =
            refPos += op_l
            quePos += op_l
            first_op = False
        elif m == "X":
            tmp_rP = refPos; tmp_qP = quePos
            for _ in range(op_l):
                tmp_rP += 1; tmp_qP += 1;
                rseq = evc_base_from(refSeq[tmp_rP-refStart]); qseq = evc_base_from(consensus[tmp_qP-1])
                if rseq == qseq: continue
                var_tags_for_coordinate_transform.append("_".join([str(tmp_rP), rseq, qseq]))

            if first_op:
                refPos += op_l; quePos += op_l
                op_l = 0
                continue
            for _ in range(op_l):
                refPos += 1; quePos += 1;
                rseq = evc_base_from(refSeq[refPos-refStart]); qseq = evc_base_from(consensus[quePos-1])
                if rseq == qseq: continue
                if haveMatch(refPos, IndelCan, 3):
                    Candidates.append([str(refPos), rseq, qseq, 'S', 0])
        elif m == "I":
            rseq = evc_base_from(refSeq[refPos-refStart])
            if first_op:
                qseq = consensus[0:op_l]
                var_tags_for_coordinate_transform.append("_".join([str(refPos), rseq, qseq]))
                quePos += op_l
                op_l = 0
                continue

            qseq = consensus[quePos-1:quePos+op_l]
            var_tags_for_coordinate_transform.append("_".join([str(refPos), rseq, qseq]))
            if op_l < 55:
                if haveMatch(refPos, IndelCan, param.GROUP_OF_VARIANT):
                    Candidates.append([str(refPos), rseq, qseq, 'I', op_l])
            quePos += op_l
        elif m == "D":
            rseq = refSeq[refPos-refStart:refPos+op_l+1-refStart]
            if first_op:
                qseq = evc_base_from(consensus[0])
                var_tags_for_coordinate_transform.append("_".join([str(refPos), rseq, qseq]))
                refPos += op_l
                op_l = 0
                continue
            
            qseq = evc_base_from(consensus[quePos-1])
            var_tags_for_coordinate_transform.append("_".join([str(refPos), rseq, qseq]))
            if op_l < 55:
                if haveMatch(refPos, IndelCan, param.GROUP_OF_VARIANT):
                    Candidates.append([str(refPos), rseq, qseq, 'D', op_l])
            refPos += op_l
        op_l = 0
    
    #return Candidates
    return Candidates, var_tags_for_coordinate_transform

def variantInfo(var, clusterF, clusterR, hap_from):
    #pos, refB, altB, refC, altC, varT

    return [var[0], var[1], var[2], clusterR, clusterF, var[3], hap_from]

def recal_ksw_score(cigar, score, Lcontig):
    INDEL_score = 0 
    open_score = 4 
    ext_score = 2
    op_len = 0
    pos_in_contig = 0
    for ch in cigar:
        if ch.isdigit():
            op_len = op_len * 10 + int(ch)
            continue
        if ch in "MI":
            pos_in_contig += op_len
        if ch in "ID" and op_len >= 25 and (pos_in_contig >= 20 and Lcontig - pos_in_contig >= 20):
            INDEL_score += (open_score + ext_score * op_len)

        op_len = 0
    
    return score + INDEL_score

def manual_correct_short_contig(cigar, msa, target, RNAME):
    op_len = 0
    cigar_list = list()
    recover_list = list()
    contain_indel = False
    pos_in_contig = 0
    pos_in_target = int(RNAME[2])
    Lcontig = len(msa)
    IndelCan = RNAME[4:]
    #if DEBUG: print(IndelCan)
    for ch in cigar:
        if ch.isdigit():
            op_len = op_len * 10 + int(ch)
            continue
        cigar_list.append([op_len, ch])
        if ch == "M":
            pos_in_contig += op_len; pos_in_target += op_len
        elif ch == "I":
            if haveMatch_strict(pos_in_target, IndelCan) and (pos_in_contig >= 10 and Lcontig - pos_in_contig >= 10):
                if DEBUG: print(pos_in_target,op_len, "I")
                contain_indel = True
            pos_in_contig += op_len
        elif ch == "D":
            if haveMatch_strict(pos_in_target, IndelCan) and (pos_in_contig >= 10 and Lcontig - pos_in_contig >= 10):
                if DEBUG: print(pos_in_target,op_len, "D")
                contain_indel = True
            pos_in_target += op_len

        #if ch in "ID" and op_len >= 5 and (pos_in_contig >= 10 and Lcontig - pos_in_contig >= 10):
        #    contain_indel = True
        op_len = 0
    if DEBUG: print("contain_indel:", contain_indel) 
    ## if contain large indel, corrected
    if not contain_indel:
        return msa, False

    pos_in_contig = 0
    pos_in_target = 0
    the_leftmost_del = 5
    the_rightmost_del = 5
    del_to_recover = 0 #5 # 10 
    for i in range(len(cigar_list)):
        op_len = cigar_list[i][0]
        ch = cigar_list[i][1]
        if ch == 'M':
            pos_in_contig += op_len
            pos_in_target += op_len
        elif ch == "I":
            pos_in_contig += op_len
        elif ch == "D":
            if (pos_in_contig < the_leftmost_del or Lcontig - pos_in_contig < the_rightmost_del) and (op_len > del_to_recover):
                recover_list.append((pos_in_contig, pos_in_target, op_len))

            pos_in_target += op_len
    
    new_msa = msa
    accumulated_dels = 0
    for dels in recover_list:
        pinc, pint, opl = dels
        pinc += accumulated_dels
        new_msa = new_msa[:pinc]+target[pint:pint+opl]+new_msa[pinc:]
        accumulated_dels += opl
    
    return new_msa, True if len(recover_list) > 0 else False

def ksw2_core(consensus, target, refSeq, refStart, RNAME, x_score):
    canList = list()
    alignments = list()
    new_consensus = list()
    for msa in consensus:
        if DEBUG: print("current consensus:", msa)
        if len(msa) == 0: continue
        alignment = ksw2_aligner(msa, target, 1, x_score)
        if DEBUG: print(alignment)
        msa, correct = manual_correct_short_contig(alignment[1], msa, target, RNAME.split('_'))
        if correct:
            alignment = ksw2_aligner(msa, target, 1, x_score)
        #if DEBUG:print(correct)
        if alignment[0] < 0:
            alignment[0] = recal_ksw_score(alignment[1], alignment[0], len(msa))

        if alignment[0] < 0: 
            if DEBUG:
                print("the consensus realign to reference, but got score < 0")
                alignment[1] = getExactMatch(alignment[1], target, msa, 0)
                alignment[1] = re.sub("(?<=\D)1I1=1D|(?<=\D)1D1=1I","2X", alignment[1])   ### added for debug
                print(alignment)

            continue

        alignment[1] = getExactMatch(alignment[1], target, msa, 0)
        alignment[1] = re.sub("(?<=\D)1I1=1D|(?<=\D)1D1=1I","2X", alignment[1])   ### added for debug

        candidate, var_tags = makeCalls(alignment, refSeq, refStart, RNAME.split('_'), msa)
        if DEBUG: print(alignment, candidate)
        canList.append(candidate)
        alignments.append(var_tags)
        new_consensus.append(msa)

    return canList, alignments, new_consensus

def mergeCoVar(canList, cluster_ids_n, Tc):
    variantList = list()
    het_n = len(canList)
    if het_n == 2:
        listF, listR = canList
        clu_F, clu_R = cluster_ids_n
        lenF = len(listF); lenR = len(listR)
        idF = 0; idR = 0
        while idF < lenF and idR < lenR:
            varF = listF[idF]; varR = listR[idR]
            if varF[0] < varR[0]:
                varinfo = variantInfo(varF, clu_F, clu_R, "FATHER")
                idF += 1
            elif varF[0] > varR[0]:
                varinfo = variantInfo(varR, clu_R, clu_F, "MOTHER")
                idR += 1
            else:
                varinfo = generate_MNP(varF, varR, clu_F, clu_R, Tc)
                idF += 1; idR += 1

            variantList.append(varinfo)

        while idF < lenF:
            varF = listF[idF]
            varinfo = variantInfo(varF, clu_F, clu_R, "FATHER")
            variantList.append(varinfo)
            idF += 1
        while idR < lenR:
            varR = listR[idR]
            varinfo = variantInfo(varR, clu_R, clu_F, "MOTHER")
            variantList.append(varinfo)
            idR += 1
    elif het_n == 1:
        for v in canList[0]:
            varinfo = variantInfo(v, Tc, 0, "PARENT")
            variantList.append(varinfo)

    return variantList

#[refPos, rseq, qseq, 'D', op_l]
def generate_MNP(ins1, ins2, clu_F, clu_R, Tc):
    # ins = ins1
    if ins1[3] == ins2[3] and ins1[2] == ins2[2] and ins1[1] == ins2[1]:
        varinfo = variantInfo(ins1, (clu_F+clu_R) if (clu_F+clu_R) < Tc else Tc, 0, "PARENT") 
    else:
        ins1[3] = ins1[3]+ ','  + ins2[3]
        ins1[2] = ins1[2] + ',' + ins2[2]
        ins1[1] = ins1[1] + ',' + ins2[1]
        varinfo = variantInfo(ins1, clu_F, clu_R, "PARENT")
    
    return varinfo

def over_candidate_density(candidates_in_window, density_threshold):
    density_over = False
    if len(candidates_in_window) > density_threshold:
        density_over = True

    return density_over

def have_neighbor_candidates_in_short_distance(candidates_in_window, variant_group_distance=param.GROUP_OF_VARIANT):
    candidates_size = len(candidates_in_window)
    for i in range(candidates_size-1):
        p1 = candidates_in_window[i].pos
        p2 = candidates_in_window[i+1].pos

        if p2 - p1 < variant_group_distance:
            return True

    return False

def is_complex_region(candidates_in_window, onlyHC_in_window, density_threshold):
    # condition 1
    if not onlyHC_in_window:
        return True

    # condition 2
    if over_candidate_density(candidates_in_window, density_threshold):
        return True

    # condition 3
    if have_neighbor_candidates_in_short_distance(candidates_in_window):
        return True

    # condition 4 all tandem repeat region .........

    return False

def assign_ref_alt(candidate):
    primary_alt_info = candidate.altinfo[0]
    altB1 = primary_alt_info.altB
    altC = primary_alt_info.altC
    varT = primary_alt_info.varT
    refB1 = candidate.refB
    if varT in "ID":
        altB = altB1[1:]
        refB = refB1+altB if varT=="D" else refB1
        altB = refB1 if varT=="D" else refB1+altB
        refC = candidate.refC - altC if candidate.refC >= altC else candidate.readC - altC
    else:
        refB = refB1; altB = altB1
        refC = candidate.readC - altC

    candidate.refB = refB 
    candidate.refC = refC
    candidate.altinfo[0].altB = altB

    return refC, altC, refB, altB, varT

def variant_grade(exist_in_hap, GQ, GQ_threshold=param.HIGH_CONFIDENCE_GQ):
    # first condition: whether in hap index
    # second condition: GQ value
    grade = -1
    if exist_in_hap:
        if GQ > GQ_threshold:
            grade = 0
        else:
            grade = 1
    else:
        if GQ > GQ_threshold:
            grade = 2
        else:
            grade = 3

    return grade

def exist_candidate_not_in_haplotype_index(interval, candidates_in_window):
    for i in candidates_in_window:
        pos = i.pos
        refB = i.refB
        altB = i.altinfo[0].altB
        key = "_".join([str(i.pos), refB, altB])

        hap_set = interval.variants[key]

        ## if one candidate not exist in haplotype index, return False and create new haplotype later
        if len(hap_set) == 0: return True

    return False

def all_candidate_not_in_haplotype_index(interval, candidates_in_window):
    Sig = True
    for i in candidates_in_window:
        pos = i.pos
        refB = i.refB
        altB = i.altinfo[0].altB
        key = "_".join([str(i.pos), refB, altB])

        hap_set = interval.variants[key]

        ## if one candidate not exist in haplotype index, return False and create new haplotype later
        if len(hap_set) > 0: Sig = False

    return Sig

def scan_the_overlaps(queries_list, reads_list):
    # [(10024, 12024), (89258, 91258), ...]
    # [[10000, 10468, 0, 'm54238_180901_011437/52298335/ccs'], [10000, 17490, 1, 'm54238_180901_011437/44762027/ccs'], ...]
    sort_list = list()
    idx = 0
    # idx是下标，1 2 3 0 分别代表起始/终止，1 2 3 0 四个数字不能改，在下面是要比较大小关系的
    for i in reads_list:
        sort_list.append([i[0], 1, idx])
        sort_list.append([i[1], 2, idx])
        idx += 1
    idx = 0
    for i in queries_list:
        sort_list.append([i[0], 3, idx])
        sort_list.append([i[1], 0, idx])
        idx += 1
    sort_list = sorted(sort_list, key = lambda x:(x[0], x[1]))
    query_set = set()
    read_set = set() # 当前扫描线覆盖的目标集合
    overlap_dict = dict()
    for node in sort_list:
        if node[1] == 1: # set2(read) left
            read_set.add(node[2])
            # 当前的所有点 都overlap了此目标
            for x in query_set:
                if queries_list[x][1] == node[0]:
                    continue
                if x not in overlap_dict:
                    overlap_dict[x] = set()
                overlap_dict[x].add(node[2])
        elif node[1] == 2: # set2(read) right
            read_set.remove(node[2])
        elif node[1] == 3: # set1(sv) left
            query_set.add(node[2])
            overlap_dict[node[2]] = set()
            # 将当前所有目标给这个点
            for x in read_set:
                overlap_dict[node[2]].add(x)
        elif node[1] == 0: # set1(sv) right
            query_set.remove(node[2])
            #temp_set = set()
            #for x in read_set:
            #    temp_set.add(x)

    for key, context in overlap_dict.items():
        overlap_dict[key] = sorted(context)

    return overlap_dict

#def overlap(s1, e1, s2, e2):
#    S = max(s1, s2)
#    E = min(e1, e2)
#
#    if S <= E: return True
#    
#    return False
#
#def get_queries_linear(ReadTree, Start, End):
#    queries = list()
#    for read in ReadTree:
#        if read.alignEnd < Start: continue
#        if read.alignStart > End: break
#        queries.append(read)
#        #if overlap(read.alignStart, read.alignEnd, Start, End):
#        #    queries.append(read)
#            
#    return queries

def overlap(s1, e1, s2, e2, targetl):
    S = max(s1, s2)
    E = min(e1, e2)
    l = E - S

    if l == targetl: return 1

    if l > param.MIN_READ_LEN_FOR_ASSEMBLY: return 0
    # if l > 0: return 0

    return -1
    
def get_queries_linear(ReadTree, Start, End):
    query_span = list()
    query_part = list()
    targetl = End - Start
    depth = 0
    for read in ReadTree:
        s, e = read[:2]
        if e < Start: continue
        if s > End: break
        if depth > param.max_depth: break

        res = overlap(s, e, Start, End, targetl)
        if res == 1:
            query_span.append(read)
            depth += 1
        elif res == 0:
            query_part.append(read)
            depth += 1

    return query_span + query_part

def average_base_quality_for_ins(qual, start, end):
    total_base_quality = sum([ord(qual[pos]) - 33 for pos in range(start, end)])
    
    return total_base_quality / (end - start)

def get_offset(ref, alt, tag_is_seq=True):
    if tag_is_seq:
        return len(alt) - len(ref)
    else:
        return int(alt) - int(ref)

def solve_cigar(edlib_info, target_list, query, read_id):
    if DEBUG: print(read_id, len(query), edlib_info)
    query = bytes.decode(query)
    cigar = edlib_info['cigar']
    ref_cur, ref_end = edlib_info['locations'][0]
    read_cur = 0
    op_len = 0
    last_op = ''
    last_len = 0
    cigar_list = []
    ans_list = []
    target_idx = 0
    for i in range(len(target_list)):
        p = target_list[i]
        if p <= ref_cur:
            ans_list.append(None)
            i += 1
        else:
            break
    target_idx = i

    if target_idx >= len(target_list):
        return ans_list

    for ch in cigar:
        if ch.isdigit():
            op_len = op_len * 10 + int(ch)
            continue
        cigar_list.append([op_len, ch])
        op_len = 0
    for i in range(len(cigar_list)):
        op_len = cigar_list[i][0]
        ch = cigar_list[i][1]
        if ch == 'S':
            read_cur += op_len
        elif ch == '=' or ch == 'X':
            while ref_cur + op_len - 1 > target_list[target_idx]:
                tp = read_cur + (target_list[target_idx] - ref_cur)
                ans_list.append([tp, 1, ch, query[tp]])
                target_idx += 1
                if target_idx == len(target_list):
                    return ans_list
            if ref_cur + op_len - 1 == target_list[target_idx]:
                if i == len(cigar_list) - 1 or cigar_list[i+1][1] == '=' or cigar_list[i+1][1] == 'X':
                    tp = read_cur + (target_list[target_idx] - ref_cur)
                    ans_list.append([tp, 1, ch, query[tp]])
                    target_idx += 1
                elif cigar_list[i+1][1] == 'I':
                    tp = read_cur + (target_list[target_idx] - ref_cur)
                    ans_list.append([tp, cigar_list[i+1][0], 'I', query[tp:tp+cigar_list[i+1][0]]])
                    target_idx += 1
                elif cigar_list[i+1][1] == 'D':
                    tp = read_cur + (target_list[target_idx] - ref_cur)
                    ans_list.append([tp, cigar_list[i+1][0], 'D', query[tp]])
                    target_idx += 1
            ref_cur += op_len
            read_cur += op_len
            
        elif ch == 'I':
            read_cur += op_len
        elif ch == 'D':
            while ref_cur + op_len > target_list[target_idx]:
                tp = max(read_cur-1, 0)
                ans_list.append([tp, op_len, ch, query[tp]])
                target_idx += 1
                if target_idx == len(target_list):
                    return ans_list
            ref_cur += op_len
        last_op = ch
        last_len = op_len
        if target_idx == len(target_list):
            return ans_list

    for i in range(target_idx, len(target_list)):
        ans_list.append(None)

    return ans_list

def get_variants_in_region(vStart, vEnd, varlist):
    region_var = list()
    for var in varlist:
        pos, refB, altB = var.split('_')
        start = int(pos); end = int(pos)
        flk = len(refB) - len(altB)
        if flk > 0: end = start + flk

        if start > vStart and end < vEnd:
            region_var.append(var)

    return region_var

def add_consensus_to_regional_hapseq(target_haps_seq, consensusList, target_seq, refSeq, refStart, vStart, name):
    canList, vartagList, new_consensus = ksw2_core(consensusList, target_seq, refSeq, refStart, name, 4)
    if DEBUG: 
        print("name:", name)
        print("target seq:", target_seq)
        print("consensus:", new_consensus)
        print("canList:", canList)
        print("vartagList:", vartagList)
    if sum(len(c) for c in canList) > 0:
        for i in range(len(canList)):
            if len(canList[i]) == 0: continue
            varlist = ["_".join(can[0:3]) for can in canList[i]]
            new_hap_id = "_".join(varlist)
            new_hap_id_vartag = "_".join(vartagList[i])
            if new_hap_id_vartag not in target_haps_seq.keys():
                target_haps_seq[new_hap_id_vartag] = [new_consensus[i], varlist, vartagList[i], vStart, 1, True]  # 1 in target

def get_regional_hapseq(haplotypes, target_haps, candidates_in_window, windowS, vStart, vEnd, 
                        consensusList, target_seq, refSeq, refStart, name):
    # haplotype from index
    pos_in_candidate = [var.pos for var in candidates_in_window]
    target_haps_seq = defaultdict(list)
    for hap_id in target_haps:
        hap = haplotypes[hap_id]
        region_var = get_variants_in_region(vStart, vEnd, hap.varlist)
        tStart = transfer_position_in_ref_to_hap(hap.varlist, vStart, windowS)
        tEnd = transfer_position_in_ref_to_hap(hap.varlist, vEnd, windowS)
        #if DEBUG: 
        #    print("windowS = {}, vStart = {}, vEnd = {}, tStart = {}, tEnd = {}, hap_len = {}".format(windowS, vStart, vEnd, tStart, tEnd, len(hap.hapseq)))
        #    print("region_var = ", region_var)

        new_hap_id = "_".join(region_var)
        if DEBUG:
            print("hap_id = {}, new_hap_id = {}".format(hap_id, new_hap_id))

        is_contain_candidate = hap_contain_candidate(region_var, pos_in_candidate) 
        target_haps_seq[new_hap_id] = [hap.hapseq[tStart+1:tEnd+1], region_var, None, vStart, 0, is_contain_candidate] # 0 in library

    # add haplotype from read poa or assembly consensus
    if len(consensusList) > 0:
        add_consensus_to_regional_hapseq(target_haps_seq, consensusList, target_seq, refSeq, refStart, vStart, name)

    return target_haps_seq

def hap_contain_candidate(region_var, pos_in_candidate):
    pos_in_hap = [int(var.split('_')[0]) for var in region_var]

    if set(pos_in_hap) & set(pos_in_candidate):
        return True
    else:
        return False


def transfer_position_in_ref_to_hap(varlist, target, refStart):
    # varlist, refstart, target
    ref_cur = refStart
    read_cur = 0
    for var in varlist:
        pos, ref, alt = var.split('_')
        pos = int(pos)
        if pos >= target:
            return read_cur + (target - ref_cur)

        offset = get_offset(ref, alt)
        if offset == 0:
            read_cur += (pos - ref_cur)
            ref_cur = pos
        elif offset > 0: # INS
            read_cur += (pos - ref_cur + len(alt))
            ref_cur = pos + 1
        else: # DEL
            read_cur += (pos - ref_cur)
            ref_cur = pos
            if ref_cur + len(ref) - 1 >= target:
                return read_cur
            ref_cur += len(ref)
            read_cur += 1

    return read_cur + (target - ref_cur)

def transfer_position_in_hap_to_ref(varlist, pos_in_hap, tag_is_seq=True):
    delta = 0
    for var in varlist:
        pos, ref, alt = var.split('_')
        pos = int(pos)
        if pos_in_hap <= pos + delta:
            return pos_in_hap - delta
        else:
            offset = get_offset(ref, alt, tag_is_seq)
            delta += offset

    return pos_in_hap - delta

def choose_haps_with_identical_align_result(identicals, target_haps_seq, align_results, max_edits):
    is_contain_candidate = False
    for idx in identicals:
        hap_id = align_results[idx][0]
        hap = target_haps_seq[hap_id]
        if hap[-1] is True:
            is_contain_candidate = True
            break

    if not is_contain_candidate and identicals[0] == 0:
        return align_results[0][0], align_results[0][1]

    hap_set = list()
    hap_with_most_var = -1; most_var = 0
    for idx in identicals:
        hap_id, align = align_results[idx]
        hap = target_haps_seq[hap_id]
        hstart, hend = align['locations'][0]
        rstart = transfer_position_in_hap_to_ref(hap[2] if hap[2] is not None else hap[1], hstart+hap[3])
        rend = transfer_position_in_hap_to_ref(hap[2] if hap[2] is not None else hap[1], hend+hap[3])
        if DEBUG:
            print(hap_id, hstart, hend, rstart, rend)
        tset = set()
        #clen = len(hap[2]) if hap[2] is not None else len(hap[1])
        clen = len(hap[1])
        if clen > most_var:
            most_var = len(hap[1])
            hap_with_most_var = idx
        for var in hap[1]:
            pos = int(var.split('_')[0])
            if DEBUG: print("pos = ", pos)
            if pos > rstart and pos < rend:
                tset.add(var)
        hap_set.append(tset)

    final_set = hap_set[0]
    for i in range(1, len(hap_set)):
        final_set = final_set.intersection(hap_set[i])
    if len(final_set) == 0:
        return None, None 
    
    if DEBUG: print("hap_with_most_var = ", hap_with_most_var)
    #hap_id, align = align_results[identicals[-1]]
    hap_id, align = align_results[hap_with_most_var]
    if align['editDistance'] > max_edits:
        return None, None
    return hap_id, align

def get_best_align_on_read_and_haps(target_haps_seq, rdseq, Haps_with_reads, read_id, max_edits=param.MAX_EDITS):
    Haps_with_reads[read_id] = defaultdict(int)
    tmp = list()
    if DEBUG: print(rdseq)
    for hap_id, hap in target_haps_seq.items():
        hapseq = hap[0]
        align = edlib.align(rdseq, hapseq, mode="HW", task="path")
        if DEBUG: print(hapseq, align['editDistance'], align['locations'], align['cigar'])
        Haps_with_reads[read_id][hap_id] = align
        tmp.append((hap_id, align))

    best_hap_id, best_align = min(tmp, key = lambda x:x[1]['editDistance'])
    # if there are more than one haplotype with same minimum editdistance
    # choose the one with longest aligned length
    target_edit_distance = best_align['editDistance']
    identicals = [idx for idx in range(len(tmp)) if tmp[idx][1]['editDistance'] == target_edit_distance]

    if DEBUG:
        print("identical_haps:")
        for idx in identicals:
            print(tmp[idx][0])

    if len(identicals) == 1:
        if DEBUG:
            print("best hap:", best_hap_id)
        if best_align['editDistance'] > max_edits:
            return None, None
        return best_hap_id, best_align
    
    best_hap_id, best_align = choose_haps_with_identical_align_result(identicals, target_haps_seq, tmp, max_edits)

    if DEBUG:
        print("best hap:", best_hap_id)

    return best_hap_id, best_align

def choose_the_problematic_haplotype(optimal_haps, MAX_HAPs = 2):
    problematic_haplotype = list() 
    candidate_haplotype = list()
    order_list = sorted(optimal_haps.items(), key = lambda x:len(x[1]), reverse=True)
    
    for info in order_list[0:MAX_HAPs]:
        if len(info[1]) >= param.MIN_NUM_READ_SUPPORT_HAPLOTYPE:
            candidate_haplotype.append(info[0])
        else:
            problematic_haplotype.append(info[0])

    for info in order_list[MAX_HAPs:]:
        problematic_haplotype.append(info[0])

    return candidate_haplotype, problematic_haplotype


def realign_reads_in_problematic_hap_to_candidate_hap(problematic_haplotype, candidate_haplotype, 
                                                    Haps_with_reads, optimal_haps, non_aligned_read):
    target_read_id = list()
    for phap in problematic_haplotype:
        target_read_id.extend([r[0] for r in optimal_haps[phap]])
    target_read_id.extend(non_aligned_read)
    for rid in target_read_id:
        tmp = list()
        for chap in candidate_haplotype:
            align = Haps_with_reads[rid][chap]
            tmp.append((chap, align))

        best_hap_id, best_align = min(tmp, key = lambda x:x[1]['editDistance'])
        same_edit_cnt = 0
        for chap, align in tmp:
            if align['editDistance'] == best_align['editDistance']:
                same_edit_cnt += 1
        if same_edit_cnt == 1:
            optimal_haps[best_hap_id].append((rid, best_align))

def get_all_pos_in_hap(tmp_var_list, vStart, collapsed):
    map2haps = list()
    for col in collapsed:
        tStart = transfer_position_in_ref_to_hap(tmp_var_list, int(col.split("_")[0])-1, vStart) ## ref is 1-based so -1
        map2haps.append(tStart)

    return map2haps

def collapsed_candidates(candidate_haplotype, target_haps_seq, compare=False, tStart=0, tEnd=0):
    #collapsed = set() 
    collapsed = defaultdict(int)
    for hap_id in candidate_haplotype:
        var = target_haps_seq[hap_id][1]
        for v in var:
            pos = int(v.split("_")[0])
            if compare:
                if pos >= tStart and pos <= tEnd: collapsed[v] = 1
            else:
                collapsed[v] = 1

    return sorted(collapsed.keys(), key = lambda x: int(x.split("_")[0]))

def variant_intersection(collapsed, tmp_var_list):
    support_or_reject = [False for i in range(len(collapsed))]

    for i in range(len(collapsed)):
        if collapsed[i] in tmp_var_list:
            support_or_reject[i] = True

    return support_or_reject

def var_length(var):
    _, ref, alt = var.split('_')
    lr = len(ref); la = len(alt)
    
    return la - lr

def collect_bases_in_target_position(optimal_haps, candidate_haplotype, target_haps_seq, quals_list, query_list, vStart, tStart, tEnd):
    collapsed = collapsed_candidates(candidate_haplotype, target_haps_seq, compare=True, tStart=tStart, tEnd=tEnd)

    if len(collapsed) == 0: return None

    support_dict = defaultdict(list)
    reject_dict = defaultdict(list)
    
    if DEBUG: print("collapsed:", collapsed)
    for hap_id in candidate_haplotype:
        tmp_var_list = target_haps_seq[hap_id][1]
        read_and_edlib_info = optimal_haps[hap_id]
        tagvar = target_haps_seq[hap_id][2]
        if tagvar is None:
            tagvar = tmp_var_list
        if DEBUG: print("tagvar:", tagvar, vStart)
        map2haps = get_all_pos_in_hap(tagvar, vStart, collapsed)
        s_or_r = variant_intersection(collapsed, tmp_var_list)
        if DEBUG: print("tmp_var_list:", tmp_var_list)
        if DEBUG: print("map2haps:", map2haps, s_or_r)

        for read_id, edlib_info in read_and_edlib_info:
            map2read = solve_cigar(edlib_info, map2haps, query_list[read_id], read_id)
            if DEBUG: print("map2read:", map2read)
            for j in range(len(map2read)):
                if map2read[j] is None: continue
                Sig = s_or_r[j]
                pos_in_read, op_len, ch, _ = map2read[j]
                key = collapsed[j]
                varl = var_length(key)
                qual_in_read = quals_list[read_id][pos_in_read:pos_in_read+op_len]
                QL = len(quals_list[read_id])
                if ch == "=":
                    od = ord(qual_in_read) - 33
                    if Sig is True:
                        if varl > 0:
                            tl = varl
                            if pos_in_read + varl >= QL:
                                tl = QL - pos_in_read
                            quals = quals_list[read_id][pos_in_read:pos_in_read+1+tl]
                            ava_od = sum(ord(bq) - 33 for bq in quals) / (tl+1)
                            support_dict[key].append(int(ava_od))
                        elif varl < 0:
                            #quals = quals_list[read_id][pos_in_read-3:pos_in_read+3]
                            #ava_od = sum(ord(bq) - 33 for bq in quals) / 6 
                            #support_dict[key].append(int(ava_od))
                            support_dict[key].append(od)
                        else:
                            support_dict[key].append(od)

                        #support_dict[key].append(od)
                    else:
                        reject_dict[key].append(od)
                elif ch == "X":
                    od = ord(qual_in_read) - 33
                    if Sig is True:
                        reject_dict[key].append(od)
                    else:
                        support_dict[key].append(od)
                elif ch == "I":
                    ava_od = sum(ord(bq) - 33 for bq in qual_in_read) / op_len
                    if Sig is True:
                        reject_dict[key].append(int(ava_od))
                    else:
                        support_dict[key].append(int(ava_od))
                elif ch == "D":
                    qual_in_read = quals_list[read_id][pos_in_read-1:pos_in_read+2]
                    ava_od = sum(ord(bq) - 33 for bq in qual_in_read) / 3 
                    if Sig is True:
                        reject_dict[key].append(ava_od)
                    else:
                        support_dict[key].append(ava_od)

    return [support_dict, reject_dict]

#def calculate_likelihood(prob_all_reads_give_haps):
#    prob_for_var = prob_all_reads_give_haps[:,0]
#    prob_for_ref = prob_all_reads_give_haps[:,1]
#
#    likelihood_var_var = reduce(lambda x,y:x*y, [(prob+prob)/2 for prob in prob_for_var])
#    likelihood_ref_ref = reduce(lambda x,y:x*y, [(prob+prob)/2 for prob in prob_for_ref])
#    likelihood_ref_var = reduce(lambda x,y:x*y, [(prob_var+prob_ref)/2 for prob_var,prob_ref in np.column_stack((prob_for_ref, prob_for_var))])
#
#    likelihood_ref_ref = max(likelihood_ref_ref, param._MAX_LIKELIHOODSCORE)
#    likelihood_var_var = max(likelihood_var_var, param._MAX_LIKELIHOODSCORE)
#    likelihood_ref_var = max(likelihood_ref_var, param._MAX_LIKELIHOODSCORE)
#
#    if DEBUG: print(likelihood_ref_ref, likelihood_ref_var, likelihood_var_var)
#
#    log10_probs = [math.log10(prob) for prob in [likelihood_ref_ref, likelihood_ref_var, likelihood_var_var]]
#    normalize_probs = list(normalize_log10_probs(log10_probs))
#    real_probs = toRealSpace(normalize_probs)
#
#    if DEBUG: print("log10_probs:", log10_probs)
#    if DEBUG: print("normalize:", normalize_probs)    
#    if DEBUG: print("real space:", real_probs)
#
#    GT, GQ, QUAL, PL = computer_quals(real_probs, 2)
#
#    return [GT, GQ, QUAL, real_probs, PL]
#
#def resolve_the_probs_new(support_info, candidate_haplotype, target_haps_seq):
#    collapsed = list()
#    for chap in candidate_haplotype:
#        varlist = target_haps_seq[chap][1]
#        collapsed.extend(varlist)
#
#    collapsed = set(collapsed)
#    support_dict, reject_dict = support_info
#    if DEBUG:
#        print("support_dict:", support_dict)
#        print("reject_dict:", reject_dict)
#    res_for_each_candidate = defaultdict(int)
#
#    for col in collapsed:
#        key = col
#        prob_all_reads_give_candidate = list()
#        for od in support_dict[key]:
#            prob_for_reject = math.pow(param._EXP_BASE, -od / 10)  
#            prob_all_reads_give_candidate.append([1 - prob_for_reject, prob_for_reject])
#
#        for od in reject_dict[key]:
#            prob_for_support = math.pow(param._EXP_BASE, -od / 10)  
#            prob_all_reads_give_candidate.append([prob_for_support, 1 - prob_for_support])
#        
#        if len(prob_all_reads_give_candidate) <= param.minCNT:
#            continue
#
#        prob_all_reads_give_candidate = np.array(prob_all_reads_give_candidate, dtype=np.float32)
#        if DEBUG: print("probs_all:", prob_all_reads_give_candidate)
#        res = calculate_likelihood(prob_all_reads_give_candidate)
#        res_for_each_candidate[key] = [res, len(support_dict[key]), len(reject_dict[key])]
#
#    return res_for_each_candidate

#chr22:20000001 A->C 1/1  A->T 0/1
def re_assign_conflicting_multiple_allele(res_for_each_candidate):
    allele_in_pos = defaultdict(list)
    for key in res_for_each_candidate:
        pos = key.split('_')[0]
        allele_in_pos[pos].append(key+"#"+res_for_each_candidate[key][0][0])

    if DEBUG: print("allele_in_pos", allele_in_pos)

    for pos, alleles in allele_in_pos.items():
        if len(alleles) != 2: continue
        ale1, ale2 = alleles
        key1, typ1 = ale1.split('#')
        key2, typ2 = ale2.split('#')
        GQ1 = res_for_each_candidate[key1][0][1]
        GQ2 = res_for_each_candidate[key2][0][1]
        if typ1 == '1/1' and typ2 != '0/0':
            if GQ1 > GQ2:
                res_for_each_candidate[key2][0][0] = '0/0'
            else:
                res_for_each_candidate[key1][0][0] = '0/0' if typ2 == '1/1' else '0/1'

        if typ2 == '1/1' and typ1 != '0/0':
            if GQ2 > GQ1:
                res_for_each_candidate[key1][0][0] = '0/0'
            else:
                res_for_each_candidate[key2][0][0] = '0/0' if typ1 == '1/1' else '0/1'

def resolve_the_probs(support_info, candidate_haplotype, target_haps_seq):
    #collapsed = list()
    #for chap in candidate_haplotype:
    #    varlist = target_haps_seq[chap][1]
    #    collapsed.extend(varlist)
    #collapsed = sorted(set(collapsed), key = lambda x: int(x.split('_')[0]))
    collapsed = collapsed_candidates(candidate_haplotype, target_haps_seq)
    support_dict, reject_dict = support_info
    if DEBUG:
        print("support_dict:", support_dict)
        print("reject_dict:", reject_dict)
    res_for_each_candidate = defaultdict(int)
    P_ERROR = {'S': 0.01, 'I':0.03, 'D':0.03}

    for col in collapsed:
        key = col
        ref, alt = key.split('_')[1:]
        varT = "S" if len(ref) == len(alt) else "I"
        prob_all_reads_give_candidate = list()
        #refC = len(reject_dict[key])
        #altC = len(support_dict[key])
        refC = sum([1 if od >= param.MIN_BQ_FOR_HOMOREF_RECAL else 0 for od in reject_dict[key]])
        altC = sum([1 if od >= param.MIN_BQ_FOR_HOMOREF_RECAL else 0 for od in support_dict[key]])
        for od in support_dict[key]:
            prob_for_reject = math.pow(param._EXP_BASE, -od / 10)  
            prob_all_reads_give_candidate.append([1 - prob_for_reject, prob_for_reject])

        for od in reject_dict[key]:
            prob_for_support = math.pow(param._EXP_BASE, -od / 10)  
            prob_all_reads_give_candidate.append([prob_for_support, 1 - prob_for_support])
        
        if len(prob_all_reads_give_candidate) < param.minCNT:
            continue

        prob_all_reads_give_candidate = np.array(prob_all_reads_give_candidate, dtype=np.float32)
        if DEBUG: print("probs_all:", prob_all_reads_give_candidate)
        res = calculate_likelihood(prob_all_reads_give_candidate, refC, altC, P_ERROR[varT], varT)
        res_for_each_candidate[key] = [res, len(support_dict[key]), len(reject_dict[key])]

    return res_for_each_candidate

def calculate_likelihood(prob_all_reads_give_haps, refC, altC, perror, varT):
    prob_for_var = prob_all_reads_give_haps[:,0]
    prob_for_ref = prob_all_reads_give_haps[:,1]

    likelihood_var_var = reduce(lambda x,y:x*y, [(prob+prob)/2 for prob in prob_for_var])
    likelihood_ref_ref = reduce(lambda x,y:x*y, [(prob+prob)/2 for prob in prob_for_ref])
    likelihood_ref_var = reduce(lambda x,y:x*y, [(prob_var+prob_ref)/2 for prob_var,prob_ref in np.column_stack((prob_for_ref, prob_for_var))])

    likelihood_ref_ref = max(likelihood_ref_ref, param._MAX_LIKELIHOODSCORE)
    likelihood_var_var = max(likelihood_var_var, param._MAX_LIKELIHOODSCORE)
    likelihood_ref_var = max(likelihood_ref_var, param._MAX_LIKELIHOODSCORE)

    if DEBUG: print(likelihood_ref_ref, likelihood_ref_var, likelihood_var_var)

    log10_probs = [math.log10(prob) for prob in [likelihood_ref_ref, likelihood_ref_var, likelihood_var_var]]
    normalize_probs = list(normalize_log10_probs(log10_probs))
    real_probs = toRealSpace(normalize_probs)

    if DEBUG: print("log10_probs:", log10_probs)
    if DEBUG: print("normalize:", normalize_probs)    
    if DEBUG: print("real space:", real_probs)

    GT, GQ, QUAL, PL = computer_quals(real_probs, 2)
    GL = real_probs
    
    #if DEBUG: 
    #    print(GT, GQ, QUAL, real_probs)
    #    print(refC, altC)
    #if varT != "S" and GT == '0/0':
    #    GL2, _ = cal_gt(refC, [altC], perror, perror)

    #    if DEBUG:
    #        print(GL2)

    #    new_prob = [(real_probs[i]+GL2[i])/2 for i in range(len(real_probs))]

    #    GT2, GQ2, QUAL2, PL2 = computer_quals(new_prob, 2)

    #    if DEBUG:
    #        print(GT2, GQ2, QUAL2, new_prob)
    #    
    #    GT = GT2; GQ = GQ2; QUAL = QUAL2; PL = PL2; GL = new_prob

    return [GT, GQ, QUAL, GL, PL]

def apply_variant(haplotype, variant):
    position, variant_type, data = variant
    if variant_type == 'S':
        return haplotype[:position] + data + haplotype[position+1:]
    elif variant_type == 'I':
        return haplotype[:position] + data + haplotype[position:]
    elif variant_type == 'D':
        return haplotype[:position] + haplotype[position+data:]
    else:
        raise ValueError(f"Unknown variant type {variant_type}")

def generate_haplotypes(reference, variants):
    haplotypes = list()
    for variant in variants:
        haplotypes.append(apply_variant(reference, variant))
    
    return haplotypes

def assign_likelihood_for_each_candidate(target_haps_seq, optimal_haps, 
                                            candidate_haplotype, quals_list, query_list, vStart, tStart, tEnd):
    support_info = collect_bases_in_target_position(optimal_haps, candidate_haplotype, 
                                                        target_haps_seq, quals_list, query_list, vStart, tStart, tEnd)

    if support_info is None: return None

    res_for_each_candidate = resolve_the_probs(support_info, candidate_haplotype, target_haps_seq)
    
    if DEBUG:
        print("before re-assing:")
        print(res_for_each_candidate)
    re_assign_conflicting_multiple_allele(res_for_each_candidate)

    return res_for_each_candidate

