import math

#Extracting parameters
REPO_NAME="module_1_ExtractVariantCandidate"


# module 1
max_depth = 90
maximum_variant_length = 51
minMQ = 20 #20 for gatk  5 for skat
minBQ = 13 # 10 for gatk
min_coverage = 2
default_threads = 4
minCov_for_snp = 2
minCov_for_indel = 2
minRatio_snp = 0.1
minRatio_indel = 0.1
min_r_snp_HC = 0.3 #0.3
min_r_indel_HC = 0.2 #0.2
min_c_snp_HC = 15 #15
min_c_indel_HC = 15 #15
max_step_for_read_query = 500
sample_count_per_round = 500
MIN_AVE_DEPTH = 8
MIN_RATIO_HET_TO_HOMO = 0.9 # 0.9
MIN_RATIO_HET_TO_HOMO_IN_REPEAT = 0.9 # 0.9

# module 2
used_depth = 89 #60
perror_for_snp = 0.03
perror_for_indel = 0.03
ratio_identity_snp = 0.2
ratio_identity_indel = 0.3
minCNT = 2
windowSize = 300
flanking = 40
consensusMode = "assembly"
maxAssemblyCount = 2


expandRegion = 1000
expandRegion_L = 1000000
# 2316 = 2048 +256 + 8 + 4； 3340 = 2048 + 1024 +256 + 8 + 4; 3332 = 2048 + 1024 + 256 + 4; 1284 = 1024 + 256 + 4
SAMTOOLS_VIEW_FILTER_FLAG = 3332 
chunk_size = 10000000
NON_GAP_FLANK = 30 # 30
GROUP_OF_VARIANT = 15 #15 
MAX_FLANK_FOR_REPEAT_ASSEMBLY = 100

MAX_NUM_ERROR = 3 # max number of errors in non gap alignment
MIN_NUM_READ_SUPPORT_HAPLOTYPE = 2 # min number of reads (alignments) supporting a haplotype
MIN_BASE_QUALITY_FOR_MISMATCH = 20

CONFIDENCE_KMER = 5 #5
MISMATCH_GROUP_DISTANCE = 3

HIGH_CONFIDENCE_GQ = 30

MIN_READ_LEN_FOR_ASSEMBLY = 20 # the min query length used for aseembly to avoid bug errors

zstd='zstd'
lz4='lz4'

_MAX_LIKELIHOODSCORE = 1e-250
_MAX_PROB = 1.0
_MAX_EXP = -30
_EXP_BASE = math.e #2

PERFECT_ALIGN_NUM = 3

MAX_EDITS=30 #100 #8

MIN_GQ_TO_RECAL=20 #8
MIN_QUAL_TO_RECAL=8
MIN_BQ_FOR_HOMOREF_RECAL=20
MIN_BQCNT_FOR_HOMOREF_RECAL=2

LARGE_INDEL_RECAL_LEN_1=20
LARGE_INDEL_RECAL_LEN_2=5
