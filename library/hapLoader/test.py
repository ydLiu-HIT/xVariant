#!/usr/bin/env python
# coding=utf-8
import hapLoader as hl
import sys 

chrID = int(sys.argv[1])
bg = int(sys.argv[2])
ed = int(sys.argv[3])
fp = "/home/user/zhanganqi/gyli/5_4_pan_index/2.5W/index/"
A = hl.load_library(fp, chrID, bg, ed)

#c = 'ACGT'
#d = hl.load_hap_seq(A,B,c,2)

print(A)
