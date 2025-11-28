
#include <stdio.h>
#include <string.h>
#include <iostream>
#include <string>
#include "haplotype_index.hpp"
// #include "SV_handler.hpp"

#define PY_SSIZE_T_CLEAN
#include<Python.h>

// std::vector<char> & Window_block_handler::unfold_hap_seq(uint8_t * bin_hap_seq, uint64_t hap_seq_len, std::string & ref, bool generate_modify_string, bool generate_var_list, int kmer_size_alt_string){
// 	//get hap seq:
// 	std::vector<char> & rst_haplotype = rst_haplotype_BUFF;
// 	rst_haplotype.clear();
// 	//modify string init:
// 	if(generate_modify_string){
// 		kmer_size_alt_string = MAX(kmer_size_alt_string, 22);
// 		modify_info.clear();
// 		int modify_info_size = ref.size();
// 		for(int i = 0; i < modify_info_size; i++){
// 			modify_info.emplace_back(i);
// 		}
// 	}
// 	uint32_t c_ref_pos = 0;
// 	uint32_t c_alt_pos = 0;
// 	if(generate_var_list){
// 		var_l.clear();
// 	}

// 	//generate hap strings
// 	for(uint32_t i = 0; i < hap_seq_len;){
// 		if((bin_hap_seq[i] & 1) == 1){//match
// 			int match_len = 0;
// 			for(;i < hap_seq_len && (bin_hap_seq[i] & 1) == 1; i++){ match_len += (bin_hap_seq[i] >> 1); }
// 			uint32_t max_load_pos = MIN(c_ref_pos + match_len, ref.size());
// 			if(c_ref_pos < max_load_pos)
// 				rst_haplotype.insert(rst_haplotype.end(), ref.begin() + c_ref_pos, ref.begin() + max_load_pos);
// 			c_ref_pos += match_len;
// 			c_alt_pos += match_len;
// 		}
// 		else if((bin_hap_seq[i] & 2) == 0){//SNP or DEL
// 			uint8_t real_data = (bin_hap_seq[i] >> 2);
// 			if(real_data <= 63 && real_data >= 60){//SNP
// 				char SNV_char = "ACGT"[(real_data) - 60];
// 				i++;
// 				rst_haplotype.emplace_back(SNV_char);
// 				if(generate_modify_string){
// 					for(int mod_kmer_i = 0; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
// 						if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
// 							modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
// 						}
// 					}
// 				}
// 				if(generate_var_list){
// 					std::string REF; REF.insert(REF.begin(),ref.begin() + c_ref_pos, ref.begin() + c_ref_pos + 1);
// 					std::string ALT; ALT.insert(ALT.begin(),rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + 1);
// 					var_l.emplace_back(c_ref_pos, REF, ALT);
// 				}
// 				c_ref_pos += 1;
// 				c_alt_pos += 1;
// 			}else{//short del
// 				uint32_t del_length = real_data;
// 				xassert(del_length > 0 && del_length < 50,"");
// 				i++;
// 				if(generate_modify_string){
// 					for(int mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
// 						if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
// 							modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
// 						}
// 					}
// 				}
// 				if(generate_var_list){
// 					std::string REF;  std::string ALT;
// 					if(c_ref_pos >= 1){
// 						REF.insert(REF.begin(),ref.begin() + c_ref_pos - 1, ref.begin() + c_ref_pos + del_length);
// 						ALT.insert(ALT.begin(),ref.begin() + c_ref_pos - 1, ref.begin() + c_ref_pos);
// 					}else{//deletion reach the edge of windows block
// 						REF.insert(REF.begin(),ref.begin() + c_ref_pos, ref.begin() + c_ref_pos + del_length);
// 						ALT.append("_");
// 					}
// 					var_l.emplace_back(c_ref_pos - 1, REF, ALT);
// 				}
// 				c_ref_pos += del_length;
// 			}
// 		}else{//short INS or SV
// 			uint8_t real_data = (bin_hap_seq[i] >> 2);
// 			if((real_data) == 63){//long DEL
// 				uint32_t del_length = ((bin_hap_seq[i+1]) << 16) + (bin_hap_seq[i + 2] << 8) + (bin_hap_seq[i+3]);
// 				i+= 4;
// 				//skip the long DEL in this function
// 				if(false){
// 					if(generate_modify_string){
// 						for(int mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
// 							if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
// 								modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
// 							}
// 						}
// 					}
// 					c_ref_pos += del_length;//todo:: consider the condition when the deletion is too long
// 				}
// 			}else{//INS
// 				bool is_long_ins = ((real_data) == 62);
// 				uint32_t ins_length = 0;
// 				if(is_long_ins){
// 					ins_length = ((bin_hap_seq[i+1]) << 16) + (bin_hap_seq[i + 2] << 8) + (bin_hap_seq[i+3]);
// 					i += 4 + ins_length;
// 				}
// 				else{
// 					ins_length = real_data;
// 					i += 1 + ins_length;
// 				}
// 				//skip the long INS in this function
// 				if(!is_long_ins){
// 					uint64_t be_ins_pos = rst_haplotype.size();
// 					rst_haplotype.resize(rst_haplotype.size() + ins_length);
// 					for(uint32_t i_char_idx = 0; i_char_idx < ins_length; i_char_idx++){
// 						rst_haplotype[be_ins_pos + i_char_idx] = bin_hap_seq[i - ins_length + i_char_idx];
// 					}
// 					if(generate_modify_string){
// 						modify_info.resize(rst_haplotype.size());
// 						for(uint32_t mod_kmer_i = 0; mod_kmer_i < ins_length; mod_kmer_i++){
// 							if(c_alt_pos + mod_kmer_i < (long int)modify_info.size()){
// 								modify_info[c_alt_pos + mod_kmer_i].is_modified =  true;
// 							}
// 						}
// 						for(int mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
// 							if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
// 								modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
// 							}
// 						}
// 					}

// 					if(generate_var_list){
// 						std::string REF;  std::string ALT;
// 						if(c_ref_pos >= 1){
// 							REF.insert(REF.begin(),rst_haplotype.begin() + c_alt_pos - 1, rst_haplotype.begin() + c_alt_pos);
// 							ALT.insert(ALT.begin(),rst_haplotype.begin() + c_alt_pos - 1, rst_haplotype.begin() + c_alt_pos + ins_length);
// 						}else{//deletion reach the edge of windows block
// 							REF.append("_");
// 							ALT.insert(ALT.begin(),rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + ins_length);
// 						}
// 						var_l.emplace_back(c_ref_pos - 1, REF, ALT);
// 					}
// 					c_alt_pos += ins_length;
// 				}
// 			}
// 		}
// 	}
// 	if(generate_modify_string){
// 		modify_info.resize(rst_haplotype.size());
// 	}
// 	return rst_haplotype;
// }


std::vector<char> & Window_block_handler::unfold_hap_seq(uint8_t * bin_hap_seq, uint64_t hap_seq_len, std::string & ref, bool generate_modify_string, bool generate_var_list, int kmer_size_alt_string){
	//get hap seq:
	std::vector<char> & rst_haplotype = rst_haplotype_BUFF;
	rst_haplotype.clear();
	//modify string init:
	if(generate_modify_string){
		kmer_size_alt_string = MAX(kmer_size_alt_string, 22);
		modify_info.clear();
		int modify_info_size = ref.size();
		for(int i = 0; i < modify_info_size; i++){
			modify_info.emplace_back(i);
		}
	}
	uint32_t c_ref_pos = 0;
	uint32_t c_alt_pos = 0;
	if(generate_var_list){
		var_l.clear();
	}

	//generate hap strings
	for(uint32_t i = 0; i < hap_seq_len;){
		if((bin_hap_seq[i] & 1) == 1){//match
			int match_len = 0;
			for(;i < hap_seq_len && (bin_hap_seq[i] & 1) == 1; i++){ match_len += (bin_hap_seq[i] >> 1); }
			// debug code
			match_len = (c_ref_pos + match_len > ref.size())?(ref.size() - c_ref_pos):match_len;
			uint32_t max_load_pos = MIN(c_ref_pos + match_len, ref.size());
			if(c_ref_pos < max_load_pos)
				rst_haplotype.insert(rst_haplotype.end(), ref.begin() + c_ref_pos, ref.begin() + max_load_pos);
			c_ref_pos += match_len;
			c_alt_pos += match_len;
		}
		else if((bin_hap_seq[i] & 2) == 0){//SNP or DEL
			uint8_t real_data = (bin_hap_seq[i] >> 2);
			if(real_data <= 63 && real_data >= 60){//SNP
				char SNV_char = "ACGT"[(real_data) - 60];
				i++;
				rst_haplotype.emplace_back(SNV_char);
				if(generate_modify_string){
					for(int mod_kmer_i = 0; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
						if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
							modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
						}
					}
				}
				if(generate_var_list){
					std::string REF; REF.insert(REF.begin(),ref.begin() + c_ref_pos, ref.begin() + c_ref_pos + 1);
					std::string ALT; ALT.insert(ALT.begin(),rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + 1);
					var_l.emplace_back(c_ref_pos, REF, ALT);
					if(c_ref_pos < 75 || c_ref_pos > 225 ){
						rst_haplotype.erase(rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + var_l.back().ALT.size());
						rst_haplotype.insert(rst_haplotype.begin() + c_alt_pos, var_l.back().REF.begin(), var_l.back().REF.end());
						var_l.erase(var_l.end() - 1);
					}
				}
				c_ref_pos += 1;
				c_alt_pos += 1;
			}else{//short del
				uint32_t del_length = real_data;
				xassert(del_length > 0 && del_length < 50,"");
				i++;
				if(generate_modify_string){
					for(int mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
						if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
							modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
						}
					}
				}
				if(generate_var_list){
					std::string REF;  std::string ALT;
					if(c_ref_pos >= 1){
						REF.insert(REF.begin(),ref.begin() + c_ref_pos - 1, ref.begin() + c_ref_pos + del_length);
						ALT.insert(ALT.begin(),ref.begin() + c_ref_pos - 1, ref.begin() + c_ref_pos);
					}else{//deletion reach the edge of windows block
						REF.insert(REF.begin(),ref.begin() + c_ref_pos, ref.begin() + c_ref_pos + del_length);
						ALT.append("_");
					}
					var_l.emplace_back(c_ref_pos - 1, REF, ALT);

					if(c_ref_pos < 75 || c_ref_pos > 225 ){
						//rst_haplotype.erase(rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + var_l.back().ALT.size());
						rst_haplotype.insert(rst_haplotype.begin() + c_alt_pos, var_l.back().REF.begin() + 1, var_l.back().REF.end());
						var_l.erase(var_l.end() - 1);
						// c_ref_pos -= del_length;
						c_alt_pos += del_length;
					}

				}
				c_ref_pos += del_length;
			}
		}else{//short INS or SV
			uint8_t real_data = (bin_hap_seq[i] >> 2);
			if((real_data) == 63){//long DEL
				uint32_t del_length = ((bin_hap_seq[i+1]) << 16) + (bin_hap_seq[i + 2] << 8) + (bin_hap_seq[i+3]);
				i+= 4;
				//skip the long DEL in this function
				if(false){
					if(generate_modify_string){
						for(int mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
							if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
								modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
							}
						}
					}
					c_ref_pos += del_length;//todo:: consider the condition when the deletion is too long
				}
			}else{//INS
				bool is_long_ins = ((real_data) == 62);
				uint32_t ins_length = 0;
				if(is_long_ins){
					ins_length = ((bin_hap_seq[i+1]) << 16) + (bin_hap_seq[i + 2] << 8) + (bin_hap_seq[i+3]);
					i += 4 + ins_length;
				}
				else{
					ins_length = real_data;
					i += 1 + ins_length;
				}
				//skip the long INS in this function
				if(!is_long_ins){
					uint64_t be_ins_pos = rst_haplotype.size();
					rst_haplotype.resize(rst_haplotype.size() + ins_length);
					for(uint32_t i_char_idx = 0; i_char_idx < ins_length; i_char_idx++){
						rst_haplotype[be_ins_pos + i_char_idx] = bin_hap_seq[i - ins_length + i_char_idx];
					}
					if(generate_modify_string){
						modify_info.resize(rst_haplotype.size());
						for(uint32_t mod_kmer_i = 0; mod_kmer_i < ins_length; mod_kmer_i++){
							if(c_alt_pos + mod_kmer_i < (long int)modify_info.size()){
								modify_info[c_alt_pos + mod_kmer_i].is_modified =  true;
							}
						}
						for(int mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
							if(c_alt_pos - mod_kmer_i >= 0 && c_alt_pos - mod_kmer_i < (long int)modify_info.size()){
								modify_info[c_alt_pos - mod_kmer_i].is_modified =  true;
							}
						}
					}

					if(generate_var_list){
						std::string REF;  std::string ALT;
						if(c_ref_pos >= 1){
							REF.insert(REF.begin(),rst_haplotype.begin() + c_alt_pos - 1, rst_haplotype.begin() + c_alt_pos);
							ALT.insert(ALT.begin(),rst_haplotype.begin() + c_alt_pos - 1, rst_haplotype.begin() + c_alt_pos + ins_length);
						}else{//deletion reach the edge of windows block
							REF.append("_");
							ALT.insert(ALT.begin(),rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + ins_length);
						}
						var_l.emplace_back(c_ref_pos - 1, REF, ALT);

						if(c_ref_pos < 75 || c_ref_pos > 225 ){
							rst_haplotype.erase(rst_haplotype.begin() + c_alt_pos, rst_haplotype.begin() + c_alt_pos + var_l.back().ALT.size() - 1);
							//rst_haplotype.insert(rst_haplotype.begin() + c_alt_pos, var_l.back().REF.begin(), var_l.back().REF.end());
							var_l.erase(var_l.end() - 1);
							c_alt_pos -= ins_length;
						}
					}
					c_alt_pos += ins_length;
				}
			}
		}
	}
	if(generate_modify_string){
		modify_info.resize(rst_haplotype.size());
	}
	return rst_haplotype;
}

std::vector<char> & Window_block_handler::unfold_hap_seq_SV(uint8_t * bin_hap_seq, uint64_t hap_seq_len, std::string & ref, window_block_info & c_wb, bool generate_modify_string, uint32_t kmer_size_alt_string){
	//get hap seq:
	std::vector<char> & rst_haplotype = rst_haplotype_BUFF;
	rst_haplotype.clear();

	int bin_hap_se_idx = 0;
	int sv_type = SV_TYPE::flag_2_type(bin_hap_seq[bin_hap_se_idx]); bin_hap_se_idx += 1;//SV type
	bin_hap_se_idx += 2;//

	int sv_length = SV_STORE_BASIC::get_32bit(bin_hap_seq + bin_hap_se_idx); bin_hap_se_idx += 4;//SV length
	bin_hap_se_idx += 6;//pos of BP 1
	bin_hap_se_idx += 6;//pos of BP 2
	uint32_t hap_seq_length = SV_STORE_BASIC::get_32bit(bin_hap_seq + bin_hap_se_idx);

	bin_hap_se_idx += 4;//hap seq_length
	rst_haplotype.resize(hap_seq_length);
	for(uint32_t i = 0; i < hap_seq_length; i++){
		rst_haplotype[i] = (char)bin_hap_seq[bin_hap_se_idx + i];
	}
	bin_hap_se_idx += hap_seq_length;

	if(generate_modify_string){
		kmer_size_alt_string = MAX(kmer_size_alt_string, 22);
		modify_info.clear();
		uint32_t modify_info_size = hap_seq_length;
		for(uint32_t i = 0; i < modify_info_size; i++){
			modify_info.emplace_back(i);
		}
		//reset
		bin_hap_se_idx = 0;
		bin_hap_se_idx += 1;//SV type
		uint32_t alt_base_bg = SV_STORE_BASIC::get_16bit(bin_hap_seq + bin_hap_se_idx);	bin_hap_se_idx += 2;//SV type
		bin_hap_se_idx += 4;//SV length

		uint16_t chr_ID1, chr_ID2;
		uint32_t POS1, POS2;
		SV_STORE_BASIC::get_chrID_POS_pair(bin_hap_seq + bin_hap_se_idx, chr_ID1, POS1); bin_hap_se_idx += 6;//pos of BP 1
		SV_STORE_BASIC::get_chrID_POS_pair(bin_hap_seq + bin_hap_se_idx, chr_ID2, POS2); bin_hap_se_idx += 6;//pos of BP 1
		if(sv_type == SV_TYPE::INS || sv_type == SV_TYPE::DEL){
			uint32_t modified_base_bg = alt_base_bg;
			uint32_t modified_base_ed = alt_base_bg + ((sv_type == SV_TYPE::DEL)?(1):(sv_length + 1));

			//fprintf(stderr, "modify_info.size() %d\n", modify_info.size());
			for(uint32_t mod_kmer_i = modified_base_bg; mod_kmer_i < modified_base_ed; mod_kmer_i++){
				if(mod_kmer_i < modify_info.size()){
					//fprintf(stderr, "%d\n", mod_kmer_i);
					modify_info[mod_kmer_i].is_modified =  true;
				}
			}
			for(uint32_t mod_kmer_i = 1; mod_kmer_i < kmer_size_alt_string; mod_kmer_i++){
				if(alt_base_bg >= mod_kmer_i && alt_base_bg - mod_kmer_i < modify_info.size()){
					//fprintf(stderr, "%d\n", alt_base_bg - mod_kmer_i);
					modify_info[alt_base_bg - mod_kmer_i].is_modified =  true;
				}
			}
		}
	}
	return rst_haplotype;
}

void Window_block_handler::unfold_window_block_all(uint8_t * window_block_p){
	if(window_block_p_old == window_block_p)	return;
	else										window_block_p_old = window_block_p;

	block_all_hap_list.clear();
	uint32_t block_count = (window_block_p[0] << 8) + window_block_p[1];
	int c_hap_id = 0;
	uint8_t * hap_seq_load_p = window_block_p + 2;
	uint64_t hap_offset = 0;
	uint64_t hap_seq_len = 0;
	//get hap_seq_len and hap_offset
	while(true){
		if(hap_seq_load_p - window_block_p >= block_count + 2){ hap_offset = -1; break; }//out of boundary
		if(((hap_seq_load_p[0]) & 0x1) == 0){ 	hap_seq_len = ( hap_seq_load_p[0] >> 1); 															hap_seq_load_p ++;	} //one byte
		else{									hap_seq_len = ((hap_seq_load_p[0] >> 1) << 16) + (hap_seq_load_p[1] << 8) + (hap_seq_load_p[2]);	hap_seq_load_p += 3;} //three bytes
		block_all_hap_list.emplace_back();
		block_all_hap_list.back().p = window_block_p + 2 + block_count + hap_offset;
		block_all_hap_list.back().len = hap_seq_len;
		hap_offset += hap_seq_len;
		c_hap_id++;
	}
}

void Window_block_handler::unfold_window_block_i(uint8_t * window_block_p, uint64_t hap_i){
	block_i_rst_address.clear();
	if(hap_i < 0) {return;}
	uint32_t block_count = (window_block_p[0] << 8) + window_block_p[1];
	int c_hap_id = 0;
	uint8_t * hap_seq_load_p = window_block_p + 2;
	uint64_t hap_offset = 0;
	uint64_t hap_seq_len = 0;
	//get hap_seq_len and hap_offset
	while(true){
		if(hap_seq_load_p - window_block_p > block_count + 2){ hap_offset = -1; break; }//out of boundary
		if(((hap_seq_load_p[0]) & 0x1) == 0){ 	hap_seq_len = ( hap_seq_load_p[0] >> 1); 															hap_seq_load_p ++;	} //one byte
		else{									hap_seq_len = ((hap_seq_load_p[0] >> 1) << 16) + (hap_seq_load_p[1] << 8) + (hap_seq_load_p[2]);	hap_seq_load_p += 3;} //three bytes
		if(hap_i == c_hap_id) break;//find, break
		hap_offset += hap_seq_len;
		c_hap_id++;
	}
	if(hap_offset == -1){ return; }
	block_i_rst_address.p = window_block_p + 2 + block_count + hap_offset;
	block_i_rst_address.len = hap_seq_len;
}

// delete MM_idx_loader instance
static void del_hap_index_loader(PyObject *obj)
{
	free(PyCapsule_GetPointer(obj, "MM_idx_loader"));
}

// delete hap_string_loader_single_thread instance
static void del_hap_string_loader(PyObject *obj)
{
	free(PyCapsule_GetPointer(obj, "hap_string_loader_single_thread"));
}

// return MM_idx_loader class point to python using PyCapsule_New
static PyObject *PyLoader_From_hap_index_loader(MM_idx_loader *p, int must_free)
{
	return PyCapsule_New(p, "MM_idx_loader", must_free? del_hap_index_loader:NULL);
}

// return hap_string_loader_single_thread class point to python using PyCapsule_New
static PyObject *PyLoader_From_hap_string_loader(hap_string_loader_single_thread *p, int must_free)
{
	return PyCapsule_New(p, "hap_string_loader_single_thread", must_free? del_hap_string_loader:NULL);
}

//convert to MM_idx_loader
static MM_idx_loader *Py_As_hap_index_loader(PyObject *obj)
{
	return (MM_idx_loader *)PyCapsule_GetPointer(obj, "MM_idx_loader");
}

//convert to hap_string_loader_single_thread
static hap_string_loader_single_thread *Py_As_hap_string_loader(PyObject *obj)
{
	return (hap_string_loader_single_thread *)PyCapsule_GetPointer(obj, "hap_string_loader_single_thread");
}


/*Create a new MM_idx_loader and hap_string_loader_single_thread object to python*/
static PyObject *py_load_library(PyObject *self, PyObject *args)
{
	MM_idx_loader *hap_index_loader = new(MM_idx_loader);
	hap_string_loader_single_thread *hap_string_loader = new(hap_string_loader_single_thread);
	uint8_t chrID;
	uint32_t start;
	uint32_t end;

	char *idx_path_name;

	if (!PyArg_ParseTuple(args,"siii", &idx_path_name, &chrID, &start, &end)) {
		return NULL;
	}

    hap_index_loader->load_window_ID_idx(idx_path_name);

    uint32_t wb_bg = hap_string_loader->get_windows_ID(chrID, start, hap_index_loader);
    uint32_t wb_ed = hap_string_loader->get_windows_ID(chrID, end, hap_index_loader);

    // printf("wb_bg = %u, wb_ed = %u\n", wb_bg, wb_ed);

    hap_index_loader->load_part_index(idx_path_name, wb_bg, wb_ed);
    
    // std::string window_ref("AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA");
    // for(int i = 0; i < 7; i++)
    // {
    //     hap_index_loader->wb_info[i].show_wb(stdout);
    //     std::vector<std::string> & hap_string_buff = hap_string_loader->get_string_list(i, window_ref, hap_index_loader);
    //     int hapCnt = hap_string_buff.size();
    //     printf("here, hapcnt = %d\n", hapCnt);
    // }

    uint32_t region_st = hap_index_loader->wb_info[0].region_st;
    uint16_t region_length = hap_index_loader->wb_info[0].region_length;

	PyObject *obj1 = PyLoader_From_hap_index_loader(hap_index_loader, 1);
	PyObject *obj2 = PyLoader_From_hap_string_loader(hap_string_loader, 1);
	return Py_BuildValue("[O,O,i,i,i,i]", obj1, obj2, wb_bg, wb_ed, region_st, region_length);
}

static PyObject *py_load_hap_seq(PyObject *self, PyObject *args)
{
	MM_idx_loader *hap_index_loader;
	hap_string_loader_single_thread *hap_string_loader;
	PyObject *py_hap_index_loader;
	PyObject *py_hap_string_loader;
	uint32_t window_id;
	char *ref;

	if (!PyArg_ParseTuple(args,"OOsi",&py_hap_index_loader, &py_hap_string_loader, &ref, &window_id)) {
		return NULL;
	}

	if(!(hap_index_loader = Py_As_hap_index_loader(py_hap_index_loader)))
    {
    	return NULL;
    }

    if(!(hap_string_loader = Py_As_hap_string_loader(py_hap_string_loader)))
    {
    	return NULL;
    }

    std::string window_ref(ref);
    // printf("window_id = %u, %s\n", window_id, window_ref.c_str());

    std::vector<std::string> & hap_string_buff = hap_string_loader->get_string_list(window_id, window_ref, hap_index_loader);
    int hapCnt = hap_string_buff.size();

    // printf("here, hapcnt = %d\n", hapCnt);

    PyObject *hapList = PyList_New(hapCnt);
    for (int i = 0; i < hapCnt; ++i)
    {
    	PyList_SetItem(hapList, i, PyBytes_FromString(hap_string_buff[i].c_str()));
    }

    return Py_BuildValue("O", hapList);

}

static PyObject *py_load_hap_seq_and_var(PyObject *self, PyObject *args)
{
	MM_idx_loader *hap_index_loader;
	hap_string_loader_single_thread *hap_string_loader;
	PyObject *py_hap_index_loader;
	PyObject *py_hap_string_loader;
	uint32_t window_id;
	uint32_t window_st;
	char *ref;

	if (!PyArg_ParseTuple(args,"OOsii",&py_hap_index_loader, &py_hap_string_loader, &ref, &window_id, &window_st)) {
		return NULL;
	}

	if(!(hap_index_loader = Py_As_hap_index_loader(py_hap_index_loader)))
    {
    	return NULL;
    }

    if(!(hap_string_loader = Py_As_hap_string_loader(py_hap_string_loader)))
    {
    	return NULL;
    }

    std::string window_ref(ref);
    // printf("window_id = %u, %s\n", window_id, window_ref.c_str());

    String_list_and_var_list & slvl = hap_string_loader->get_string_list_and_var_list(window_id, window_ref, hap_index_loader);

    int hapCnt, var_cnt;
    std::string Key;
    hapCnt = slvl.hap_string_l.size();
    // printf("here, hapcnt = %d\n", hapCnt);

    int real_hap_cnt = 0;
    for (int i = 0; i < hapCnt; ++i)
    {
    	var_cnt = slvl.var_l[i].size();
    	if(var_cnt > 0)
    	{
    		real_hap_cnt += 1;
    	}
    }

    PyObject *hapList = PyList_New(real_hap_cnt);
    PyObject *varList = PyList_New(real_hap_cnt);
    
    int real_idx = 0;
    for (int i = 0; i < hapCnt; ++i)
    {
    	var_cnt = slvl.var_l[i].size();
    	if(var_cnt == 0)
    	{
    		continue;
    	}
    	PyList_SetItem(hapList, real_idx, PyBytes_FromString(slvl.hap_string_l[i].c_str()));

    	PyObject *var_keys = PyList_New(var_cnt);
    	for (int j = 0; j < var_cnt; ++j)
    	{
    		Key = std::to_string(slvl.var_l[i][j].ref_pos+window_st) + "_" + slvl.var_l[i][j].REF + "_" + slvl.var_l[i][j].ALT;
    		PyList_SetItem(var_keys, j, PyBytes_FromString(Key.c_str()));
    	}
    	PyList_SetItem(varList, real_idx, var_keys);
    	real_idx += 1;
    }

    return Py_BuildValue("O,O", hapList, varList);

}

/* Module method table */
static PyMethodDef hapMethods[] = {
	{"load_library", py_load_library, METH_VARARGS, "load haplotype index in block"},
	{"load_hap_seq", py_load_hap_seq, METH_VARARGS, "load haplotype sequence in window"},
	{"load_hap_seq_and_var", py_load_hap_seq_and_var, METH_VARARGS, "load haplotype sequence and variants in window"},
	{NULL, NULL, 0, NULL}
};

/* Module structure */
static struct PyModuleDef hapModule = {
	PyModuleDef_HEAD_INIT,
	"hapLoader",           /* name of module */
	"load haplotype in windows implement using python C API",  /* Doc string (may be NULL) */
	-1,                 /* Size of per-interpreter state or -1 */
	hapMethods       /* Method table */
};

/* Module initialization function; PyInit_moduleName */
PyMODINIT_FUNC PyInit_hapLoader(void)
{
	return PyModule_Create(&hapModule);
}

// int main(void)
// {
//     printf("I was True!\n");
// 	hap_file_loader_to_dongdong hap_file_loader;
// 	uint32_t wb_bg = 2000000;
// 	uint32_t wb_ed = 2002000;
// 	char *idx_path_name = (char *) calloc(1024, 1);
//     //hap_file_loader.load_index(idx_path_name, wb_bg, wb_ed);

//     free(idx_path_name);


// 	return 0;
// }
