#include <vector>
#include <string>
//#include <unordered_set>
//#include <map>
#include <zlib.h>
#include <stdlib.h>

#include"tools.hpp"
#include"utils.h"

#define MIN(a,b) (((a) < (b))?(a):(b))

//==================================================
struct Hap_seq_address{
	uint8_t *p;
	uint64_t len;
	void clear(){
		p = NULL;
		len = 0;
	}
};

struct Hap_seq_modify_info{
	Hap_seq_modify_info(int original_pos_){
		original_pos = original_pos_;
		is_modified = false;
	}
	Hap_seq_modify_info(){
		original_pos = -1;
		is_modified = false;
	}
	char is_modified;
	int original_pos;
	void print(){
		fprintf(stderr, " %s @ pos %d\n", is_modified?"TRUE":"False", original_pos);
	}
};

//128 bit each block, 20M * 16 = 320M
struct window_block_info{
	window_block_info(uint8_t chrID_, uint32_t region_st_, uint32_t region_ed_, uint64_t global_offset_){
		global_offset = global_offset_;
		region_st = region_st_;
		region_length = region_ed_ - region_st_;
		chrID = chrID_;
		flag = 0;
	}

	void set(uint8_t chrID_, uint32_t region_st_, uint32_t region_ed_, uint64_t global_offset_){
		global_offset = global_offset_;
		region_st = region_st_;
		region_length = region_ed_ - region_st_;
		chrID = chrID_;
		flag = 0;
	}
	window_block_info(const window_block_info & from){
		global_offset = from.global_offset;
		region_st = from.region_st;
		region_length = from.region_length;
		chrID = from.chrID;
		flag = from.flag;
	}
	window_block_info(){
		global_offset = 0;
		region_st = 0;
		region_length = 0;
		chrID = 0;
		flag = 0;
	}

	void show_wb(FILE * out){
		fprintf(out, "@ window block, global_offset %ld, region_st %d, region_length %d, chrID %d, flag %d\n", global_offset, region_st,region_length, chrID, flag);
	}

	bool is_SV(){
		return ((flag & 0x1) == 1);
	}

	uint64_t global_offset; //window block DATA in hap_database
	uint32_t region_st; //window block POS in reference
	uint16_t region_length;//window block length
	uint8_t chrID;
	uint8_t flag; //the bit7:( == 0) when it is from SNP/INDEL; ( == 1) when it is from SV;
};

struct HAP_VAR_ITEM{
	HAP_VAR_ITEM(uint32_t ref_pos_, std::string &REF_, std::string &ALT_){
		ref_pos = ref_pos_;
		std::swap(REF,REF_);
		std::swap(ALT,ALT_);
	}
	uint32_t ref_pos = 0;
	std::string REF;
	std::string ALT;
};

struct String_list_and_var_list{
	std::vector<std::string> hap_string_l;
	std::vector<std::vector<HAP_VAR_ITEM>> var_l;
};

struct Window_block_handler{
private:
	//
	std::vector<char> rst_haplotype_BUFF;
	/***
	 * unfold a hap seq and generate a haplotype string
	 * input:: (1) a pointer to the bin hap seq
	 * input:: (2) length of the bin hap seq
	 * input:: (3) the string of reference
	 *
	 * Output: the haplotype sequence
	 */
	std::vector<Hap_seq_modify_info> modify_info;
public:
	std::vector<char> & get_string(){ return rst_haplotype_BUFF; }
	std::vector<Hap_seq_modify_info> & get_modify_info(){ return modify_info; }
	//debug code:: print modify inf0
	void printf_modify_info(FILE* out){
		for(auto & h : rst_haplotype_BUFF){ fprintf(out, "%c", h); }
		fprintf(out, "\n");
		for(auto & mi : modify_info){ fprintf(out, "%c", (mi.is_modified == true)?'1':'0'); }
		fprintf(out, "\n");
	}

	std::vector<HAP_VAR_ITEM> var_l;
	std::vector<char> & unfold_hap_seq(uint8_t * bin_hap_seq, uint64_t hap_seq_len, std::string & ref, bool generate_modify_string, bool generate_var_list, int kmer_size_alt_string);

	std::vector<char> & unfold_hap_seq_SV(uint8_t * bin_hap_seq, uint64_t hap_seq_len, std::string & ref, window_block_info & c_wb, bool generate_modify_string, uint32_t kmer_size_alt_string);

	uint8_t * window_block_p_old = NULL;
	std::vector<Hap_seq_address> block_all_hap_list;
	void unfold_window_block_all(uint8_t * window_block_p);
	/***
	 * unfold one hap seq in a window block
	 * input:: (1) a pointer to the window block
	 * input:: (2) ID of the hap seq
	 *
	 * Output: block_i_rst_address of the haplotype sequence
	 */
	Hap_seq_address block_i_rst_address;
	void unfold_window_block_i(uint8_t * window_block_p, uint64_t hap_i);
};

#define SV_IDX_bucket_size 0x1fff //8K, 3G / 8k = 0.375M(blocks)
struct MM_idx_loader{
	// //PART1： deBGA index
	// //(2)UNITIG IDs
	// deBGA_INDEX unitig_idx;
	// //PART2:UNITIG MM index
	// mm_96_t* ref_mm;		uint64_t ref_mm_size;
	// uint32_t* ref_mm_idx;	uint64_t ref_mm_idx_size;
	//PART3: hap strings
	window_block_info* wb_info; uint64_t wb_info_size;
	uint8_t * wb_data; uint64_t wb_data_size;
	//PART3.1: hap search
	std::vector<int> chr_bg_wb_ID;
	int total_chr_number = 0;//total number of chr
	int step_length = 0;
	//uint32_t* sv_wb_idx;	uint64_t sv_wb_idx_size;
	bool idx_with_SV = false;
	std::vector<std::vector<uint32_t>> sv_search_idx;

	// //part4: ALT SEQ MM IDX
	// mm_96_t* alt_mm; uint64_t alt_mm_size;
	// uint32_t* alt_mm_idx; uint64_t alt_mm_idx_size;
	//part5: reference
	// Simple_ref_handler ref;

private:
	//load from file, return the true load data size(in byte)
	uint64_t load_data_from_file(const char * path_name, const char * fn, void ** data, int skip_byte, bool must_load){
		fprintf(stderr, "END loading %s\n", fn);
		char full_fn[1024] = {0};
		strcpy(full_fn, path_name);
		if(full_fn[strlen(full_fn) - 1] != '/')	 strcat(full_fn, "/");
		strcat(full_fn, fn);
		FILE *fp_us_b = NULL;
		if(must_load){
			fp_us_b = xopen (full_fn, "rb" );
		}else{
			fp_us_b = fopen (full_fn, "rb" );
			if(fp_us_b == NULL){
				(*data) = NULL;
				return 0;
			}
		}
		fseek(fp_us_b, 0, SEEK_END);// non-portable
		uint64_t file_size = ftell(fp_us_b);
		rewind(fp_us_b);
		fseek(fp_us_b, skip_byte, SEEK_SET);// non-portable
		(*data) = (uint64_t* ) xmalloc (file_size - skip_byte);
		xread ((*data), 1, file_size - skip_byte, fp_us_b);
		fclose(fp_us_b);
		return file_size;
	}


	uint64_t load_data_from_file_part(const char * path_name, const char * fn, void ** data, uint64_t bg, uint64_t ed){
		char full_fn[1024] = {0};
		strcpy(full_fn, path_name);
		if(full_fn[strlen(full_fn) - 1] != '/')	 strcat(full_fn, "/");
		strcat(full_fn, fn);
		FILE *fp_us_b = xopen (full_fn, "rb" );
		fseek(fp_us_b, bg, SEEK_SET);// non-portable
		(*data) = (uint64_t* ) xmalloc (ed - bg);
		xread ((*data), 1, ed - bg, fp_us_b);
		fclose(fp_us_b);
		return ed - bg;
	}

	void* load_chr_bg_wb_ID(const char * idx_path_name){
		char full_fn[1024] = {0};
		strcpy(full_fn, idx_path_name);
		if(full_fn[strlen(full_fn) - 1] != '/')	 strcat(full_fn, "/");
		strcat(full_fn, "chr_bg_wb_ID.bin");
		load_int_from_file(full_fn, chr_bg_wb_ID);
		return (void *)this;
	}
public:	
	void load_window_ID_idx(const char * idx_path_name){
		//try load wb_info
		wb_info_size = load_data_from_file_part(idx_path_name, "wb_info.bin", (void **)&wb_info, sizeof(window_block_info)*0 + 8, sizeof(window_block_info)*1 + 8) / sizeof(window_block_info);
		step_length = wb_info[0].region_length/2;
		if(wb_info != NULL) {free (wb_info); wb_info = NULL;}
		load_chr_bg_wb_ID(idx_path_name);
	}

	void load_part_index(const char * idx_path_name, uint32_t wb_bg, uint32_t wb_ed){
		wb_info_size = load_data_from_file_part(idx_path_name, "wb_info.bin", (void **)&wb_info, sizeof(window_block_info)*wb_bg + 8, sizeof(window_block_info)*(wb_ed+1) + 8) / sizeof(window_block_info);
		wb_data_size = load_data_from_file_part(idx_path_name, "wb_data.bin", (void **)&wb_data, wb_info[0].global_offset, wb_info[wb_ed - wb_bg].global_offset);

        wb_info_size -= 1;

		uint64_t wb_data_bg_offset = wb_info[0].global_offset;
  		for(int i = 0; i < wb_info_size; i++){
   			wb_info[i].global_offset -= wb_data_bg_offset;
  		}

  // 		printf("wb_info_size = %u\n", wb_info_size);
		// printf("wb_data_size = %u\n", wb_data_size);
	}
};


struct hap_string_loader_single_thread{
	//std::vector<std::string> hap_string_buff;
private:
	//PART3: hap strings
	Window_block_handler wbh;
	//load from file, return the true load data size(in byte)
	std::vector<std::string> hap_string_buff;
	String_list_and_var_list slvl;
	std::vector<std::vector<HAP_VAR_ITEM>> var_l;
	std::vector<std::string> & get_string_list_core(uint32_t window_ID, std::string & window_ref, window_block_info* wb_info, uint8_t* wb_data, bool generate_var_list){
		hap_string_buff.clear();
		window_block_info & c_wb = wb_info[window_ID];
		wbh.unfold_window_block_all(wb_data + c_wb.global_offset);
		//load reference:
		std::vector<Hap_seq_address> & hap_l = wbh.block_all_hap_list;
		//clear minimizer builder:
		if(generate_var_list){
			var_l.clear();
		}
		if(c_wb.is_SV()){
			std::vector<char> & hap_string = wbh.unfold_hap_seq_SV(hap_l[0].p, hap_l[0].len, window_ref, c_wb, false, 0);
			hap_string_buff.emplace_back(&(hap_string[0]));
		}else{
			for(auto & hap:hap_l){//load all haplotypes
				std::vector<char> & hap_string = wbh.unfold_hap_seq(hap.p, hap.len, window_ref, false, generate_var_list, 0);
				if(generate_var_list){
					var_l.emplace_back(wbh.var_l);
				}
				hap_string.emplace_back(0);
				hap_string_buff.emplace_back(&(hap_string[0]));
			}
		}
		if(generate_var_list){
			std::swap(slvl.hap_string_l, hap_string_buff);
			std::swap(slvl.var_l, var_l);
		}
		return hap_string_buff;
	}

	std::vector<char> & get_string_core(uint32_t window_ID, uint32_t hap_ID, std::string & window_ref, window_block_info* wb_info, uint8_t* wb_data){
		window_block_info & c_wb = wb_info[window_ID];
		wbh.unfold_window_block_all(wb_data + c_wb.global_offset);
		//load reference:
		std::vector<Hap_seq_address> & hap_l = wbh.block_all_hap_list;
		if(c_wb.is_SV()){
			xassert(hap_ID == 0, "SV has only one haplotype in one window block");
			return wbh.unfold_hap_seq_SV(hap_l[0].p, hap_l[0].len, window_ref, c_wb, false, 0);
		}else{
			return wbh.unfold_hap_seq(hap_l[hap_ID].p, hap_l[hap_ID].len, window_ref, false, false, 0);
		}
	}

	std::vector<std::vector<uint8_t>> hap_bin_buff;
	std::vector<std::vector<uint8_t>> & get_bin_data_core(uint32_t window_ID,  window_block_info* wb_info, uint8_t* wb_data){
		hap_bin_buff.clear();
		window_block_info & c_wb = wb_info[window_ID];
		wbh.unfold_window_block_all(wb_data + c_wb.global_offset);
		//load reference:
		std::vector<Hap_seq_address> & hap_l = wbh.block_all_hap_list;
		//clear minimizer builder:
		for(auto & hap:hap_l){//load all haplotypes
			hap_bin_buff.emplace_back();
			std::vector<uint8_t> c_bin_hap = hap_bin_buff.back();
			c_bin_hap.insert(c_bin_hap.begin(), hap.p, hap.p + hap.len);
			hap_bin_buff.emplace_back(c_bin_hap);
		}
		return hap_bin_buff;
	}

	//step_length is 150 normally
	//return the corresponding wb ID
	//
	int get_windows_ID_core(uint8_t chr_ID, int POS, std::vector<int> &chr_bg_wb_ID, int step_length){
		return chr_bg_wb_ID[chr_ID] + (POS - 1)/step_length;
	}

	std::vector<uint32_t> SV_wb_list_buff;
	//search SVs in a region:
	//search all SVs in region chr_ID:POS-END;
	//the result (WB ID) stored in wb_bg(include) and wb_ed (not include)
	void search_SV_IN_region_core(uint8_t chr_ID, uint32_t POS, uint32_t END,  window_block_info* wb_info, std::vector<std::vector<uint32_t>> &sv_search_idx, uint32_t &wb_bg, uint32_t &wb_ed){
		uint32_t search_bg = sv_search_idx[chr_ID][POS/SV_IDX_bucket_size];
		uint32_t search_ed = sv_search_idx[chr_ID][END/SV_IDX_bucket_size + 1];
		for(uint32_t i = search_bg; i < search_ed;i++){
			if(wb_info[i].region_st >= POS){
				wb_bg = i; break;
			}
		}
		for(uint32_t i = search_ed - 1; i >= search_bg; i--){
			if(wb_info[i].region_st < END){
				wb_ed = i; break;
			}
		}
		wb_ed += 1;
	}
public:
	//function used in python : 1
	int get_windows_ID(uint8_t chr_ID, int POS, void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		return get_windows_ID_core(chr_ID, POS, i->chr_bg_wb_ID, i->step_length);
	}
	//search SVs in a region:
	//search all SVs in region chr_ID:POS-END;
	//the result (WB ID) stored in wb_bg(include) and wb_ed (not include)
	//return the SV number
	std::vector<uint32_t> &search_SV_IN_region(uint8_t chr_ID, uint32_t POS, uint32_t END, void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		uint32_t wb_bg = UINT32_MAX; uint32_t wb_ed = 0;
		search_SV_IN_region_core(chr_ID, POS, END, i->wb_info, i->sv_search_idx, wb_bg, wb_ed);
		SV_wb_list_buff.clear();
		for(uint32_t i = wb_bg; i < wb_ed; i++){
			SV_wb_list_buff.emplace_back(i);
		}
		return SV_wb_list_buff;
	}
	std::vector<char> & get_string(uint32_t window_ID, uint32_t hap_ID, std::string & window_ref, void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		return get_string_core(window_ID, hap_ID, window_ref, i->wb_info, i->wb_data);
	}
	//function used in python : 1
	String_list_and_var_list & get_string_list_and_var_list(uint32_t window_ID, std::string & window_ref, void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		get_string_list_core(window_ID, window_ref, i->wb_info, i->wb_data, true);
		return slvl;
	}

	//function used in python : 1
	std::vector<std::string> & get_string_list(uint32_t window_ID, std::string & window_ref, void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		return get_string_list_core(window_ID, window_ref, i->wb_info, i->wb_data, false);
	}

	//function used in python : 2
	std::vector<std::vector<uint8_t>> & get_bin_data_list(uint32_t window_ID,  void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		return get_bin_data_core(window_ID,  i->wb_info, i->wb_data);
	}

	uint64_t get_hap_N(uint32_t window_ID,  void* i_){
		MM_idx_loader * i = (MM_idx_loader *)i_;
		hap_string_buff.clear();
		window_block_info & c_wb = i->wb_info[window_ID];
		wbh.unfold_window_block_all(i->wb_data + c_wb.global_offset);
		return wbh.block_all_hap_list.size();
	}

};


//============For SV   not used======================

struct SV_TYPE{
	static const int ALL = 0;
	static const int DEL = 1;
	static const int INS = 2;
	static const int DUP = 3;
	static const int TRA = 4;
	static const int INV = 5;
	static const int BND = 6;
	static const int UNKNOWN = 7;

	static int get_sv_type_int(char * sv_type_str){
			 if(strcmp(sv_type_str, "DEL") == 0) return SV_TYPE::DEL;
		else if(strcmp(sv_type_str, "INS") == 0) return SV_TYPE::INS;
		else if(strcmp(sv_type_str, "DUP") == 0) return SV_TYPE::DUP;
		else if(strcmp(sv_type_str, "TRA") == 0) return SV_TYPE::TRA;
		else if(strcmp(sv_type_str, "INV") == 0) return SV_TYPE::INV;
		else if(strcmp(sv_type_str, "BND") == 0) return SV_TYPE::BND;
		else if(strcmp(sv_type_str, "ALL") == 0) return SV_TYPE::ALL;
		else if(strcmp(sv_type_str, "all") == 0) return SV_TYPE::ALL;
		return SV_TYPE::UNKNOWN;
	}

	static uint8_t type_2_flag(int SV_type){
		uint8_t SV_flag_number = 0;
		if(SV_type == SV_TYPE::INV){	SV_flag_number = 59;	}
		if(SV_type == SV_TYPE::DUP){	SV_flag_number = 60;	}
		if(SV_type == SV_TYPE::TRA){	SV_flag_number = 61;	}
		if(SV_type == SV_TYPE::INS){	SV_flag_number = 62;	}
		if(SV_type == SV_TYPE::DEL){	SV_flag_number = 63;	}
		return (SV_flag_number << 2) + 2;
	}

	static int flag_2_type(int SV_flag){
		SV_flag = (SV_flag >> 2) & 0x3f;
		if(SV_flag == 59) return SV_TYPE::INV;
		if(SV_flag == 60) return SV_TYPE::DUP;
		if(SV_flag == 61) return SV_TYPE::TRA;
		if(SV_flag == 62) return SV_TYPE::INS;
		if(SV_flag == 63) return SV_TYPE::DEL;

		return SV_TYPE::UNKNOWN;
	}


};

struct SV_STORE_BASIC{

	static void store_16bit(std::vector<uint8_t> &hap_seq, uint16_t val){
		hap_seq.emplace_back((val >> 8) & 0xffff);
		hap_seq.emplace_back((val) & 0xff);
	}

	static void store_32bit(std::vector<uint8_t> &hap_seq, uint32_t val){
		hap_seq.emplace_back(val >> 24);//store the SV length, 24 bit
		hap_seq.emplace_back(val >> 16 & 0xffffff);//store the SV length, 24 bit
		hap_seq.emplace_back((val >> 8) & 0xffff);
		hap_seq.emplace_back((val) & 0xff);
	}

	static uint16_t get_16bit(uint8_t * hap_seq){
		return ((uint16_t)hap_seq[0] << 8) + ((uint16_t)hap_seq[1]);
	}

	static uint32_t get_32bit(uint8_t * hap_seq){
		return (((uint32_t)hap_seq[0]) << 24) + (((uint32_t)hap_seq[1]) << 16) + (((uint32_t)hap_seq[2]) << 8)  + (((uint32_t)hap_seq[3]));
	}

	static void get_chrID_POS_pair(uint8_t * hap_seq, uint16_t &chrID, uint32_t &POS){
		chrID = get_16bit(hap_seq);
		POS = get_32bit(hap_seq + 2);
	}

	static void store_chrID_POS_pair(std::vector<uint8_t> &hap_seq, uint16_t chrID, uint32_t POS){
		store_16bit(hap_seq, chrID);
		store_32bit(hap_seq, POS);
	}

};
