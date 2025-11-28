import h5py
import numpy as np


def write_to_h5(queries, h5_file, group_name, compression=True):
    group = h5_file.create_group(group_name)
    if len(queries) > 0:
        dt = h5py.string_dtype(encoding='utf-8')
        startpos_list, endpos_list, sequence_list, cigar_list, qual_list = zip(*queries)
        if not compression:
            group.create_dataset('startpos', data=np.array(startpos_list, dtype=np.int32))
            group.create_dataset('endpos', data=np.array(endpos_list, dtype=np.int32))
            group.create_dataset('sequence', data=np.array(sequence_list, dtype=dt))
            group.create_dataset('cigar', data=np.array(cigar_list, dtype=dt))
            group.create_dataset('qual', data=np.array(qual_list, dtype=dt))
        else:
            cmethod = "gzip"
            group.create_dataset('startpos', data=np.array(startpos_list, dtype=np.int32), compression=cmethod)
            group.create_dataset('endpos', data=np.array(endpos_list, dtype=np.int32), compression=cmethod)
            group.create_dataset('sequence', data=np.array(sequence_list, dtype=dt), compression=cmethod)
            group.create_dataset('cigar', data=np.array(cigar_list, dtype=dt), compression=cmethod)
            group.create_dataset('qual', data=np.array(qual_list, dtype=dt), compression=cmethod)

def read_from_h5(h5_file, group_name):
    # 读取数据
    group = h5_file[group_name]
    
    #if len(group.keys()) == 0: return []

    startpos = group['startpos'][:]
    endpos = group['endpos'][:]
    #sequences = group['sequence'][:]
    #cigars = group['cigar'][:]
    #quals = group['qual'][:]
    sequences = [s.decode('utf-8') for s in group['sequence'][:]]
    cigars = [s.decode('utf-8') for s in group['cigar'][:]]
    quals = [s.decode('utf-8') for s in group['qual'][:]]

    return [list(item) for item in zip(startpos, endpos, sequences, cigars, quals)]

def create_h5_file(h5_path, mode):
    h5_file = h5py.File(h5_path, mode) #'a/r/w'

    return h5_file

def close_h5_file(h5_file):
    h5_file.close()
