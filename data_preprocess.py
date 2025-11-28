#!/usr/bin/env python
# coding=utf-8
import shlex
import parameters as param
from utils import subprocess_popen

def cal_average_depth_from_samtools(bam_option, chrName, chrStart, chrEnd, minMQ, minBQ, sampleCnt):
    depth_for_each_sample = [0 for i in range(sampleCnt)]
    valid_for_each_sample = [0 for i in range(sampleCnt)]

    samtools_depth_process = subprocess_popen(shlex.split(
        "samtools depth %s -r %s:%d-%d --min-MQ %d --min-BQ %d --excl-flags %d" %(bam_option, chrName, chrStart, chrEnd, minMQ, minBQ, param.SAMTOOLS_VIEW_FILTER_FLAG)))

    valid_depth_threshold = 0
    for row in samtools_depth_process.stdout:
        for sample_id, dp in enumerate(row.strip().split('\t')[2:]):
            dp = int(dp)
            if dp > valid_depth_threshold: 
                valid_for_each_sample[sample_id] += 1
                depth_for_each_sample[sample_id] += dp

    samtools_depth_process.stdout.close()
    samtools_depth_process.wait()

    #for sid in range(sampleCnt):
    #    print(sid, depth_for_each_sample[sid], valid_for_each_sample[sid],depth_for_each_sample[sid] / (valid_for_each_sample[sid] + 1) )
    
    depth_list = [depth_for_each_sample[sid] / (valid_for_each_sample[sid] + 1) for sid in range(sampleCnt)]

    return [depth if depth > param.MIN_AVE_DEPTH else param.MIN_AVE_DEPTH for depth in depth_list]
