#ifndef SV_HANDLER_HPP_
#define SV_HANDLER_HPP_

extern "C"
{
#include "../clib/utils.h"
#include "../clib/bam_file.h"
#include "../clib/vcf_file.h"
}
#include <algorithm>
#include "../CPPLIB/get_option_cpp.hpp"

#include "haplotype.hpp"

//------------------------------MAIN--------------------------------------//
#define DUP_MAX_LEN 2000

//'ALL' 'DEL' 'INS' 'DUP' 'TRA' 'INV' 'BND'");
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

#define condition_chech(CONDITION, REASON_STRING)  if(CONDITION) { fprintf(stderr, "Skip %d because %s \n", cur_SV_ID - 1, REASON_STRING); continue; }

#define WINDOW_SIZE_SV 300
#define WINDOW_OVERLAP_SV 150

struct SV_VCF_HANDLER{
	char *fasta_fn = NULL;
	char *vcf_fn = NULL;
	char * wb_dump_fn = NULL;
	int window_size = 0;
	int overlap = 0;

	int minSV_len = 0;
	bool begin_at_1;
	//filers
	int all_sample = false;
	int all_type = false;
	//int all_chrom = false;
	char *special_sample_name;
	char *special_sv_type;
	//char *special_CHROM_ID;
	int special_sv_type_int;
	int special_CHROM_ID_int;

	bool discard_decoy_seq;
	bool skip_N_ref;
	bool skip_blank_ref_or_allele;

	//files
	BCF_FILE vcf_r;//vcf for read
	bcf_hdr_t *header;//vcf header
	faidx_t * fai;//index file for fasta

	int run(int argc, char *argv[]){
		fprintf(stderr, "\n\n V1.01\n\n");
		options_list l;
		add_options(l);
		l.show_command(stderr, argc + 1, argv - 1);
		//get optional parameters
		if(l.default_option_handler(argc, argv)){
			l.show_c_value(stderr); return 1;
		}
		l.show_c_value(stderr);
		if (argc - optind < 3) return l.output_usage();
		//get necessary parameters
		fasta_fn = strdup(argv[optind]);
		vcf_fn = strdup(argv[optind + 1]);
		wb_dump_fn = argv[optind + 2];

		filter_init();//filter:
		fai = fai_load(fasta_fn);//load reference
		xassert(VCF_open(&vcf_r, vcf_fn) == true, "");	header = vcf_r.header;//load vcf files

		//main function
		run_main();

		//finish program
		bcf_close(vcf_r.file);
		fai_destroy(fai);
		return 0;
	}

	void add_options(options_list &l){
	    l.add_title_string("\n");
	    l.add_title_string("  Usage:     ");  l.add_title_string(PACKAGE_NAME);  l.add_title_string("  hap_single_file_SV  [Options] [ref.fa(.gz)] [input.vcf(.gz)] [wb_dump_fn.bin]>\n");
	    l.add_title_string("  Basic:   \n");
	    l.add_title_string("    [ref.fa(.gz)]  FILE    reference files, must be the reference used to generate VCF file\n");
	    l.add_title_string("    [input.vcf(.gz)]    FILE    the input vcf file to generate the reference\n");
	    l.add_title_string("    [wb_dump_fn.bin]  FILE   the output file\n");

	    l.add_option("window_size", 	'w', "WINDOW_SIZE of haplotype window", true, WINDOW_SIZE_SV ); l.set_arg_pointer_back((void *)&window_size);
	    l.add_option("overlap",  		'o', "overlap of haplotype window", true, WINDOW_OVERLAP_SV); l.set_arg_pointer_back((void *)&overlap);

		l.add_option("minSV-len", 		'm', "min SV length, SV shorter than it will be ignored", true, 50); l.set_arg_pointer_back((void *)&minSV_len);
		l.add_option("vcf_is_1_base", 	'b', "the POS 1-base in a vcf (set to 1 when the VCF is 1-base; 0 when the VCF is 0-base)",true, true); l.set_arg_pointer_back((void *)&begin_at_1);
		//filters
		l.add_option("sample-name", 	'S', "Assigning a special sample for output, others will be filtered out", true, "ALL"); l.set_arg_pointer_back((void *)&special_sample_name);
			l.add_help_msg_back("To use this function, the VCF must have 'SAMPLE=XXX' tag");
		l.add_option("sv-type", 		'T', "Assigning a special SV type for output, others will be filtered out", true, "ALL"); l.set_arg_pointer_back((void *)&special_sv_type);
			l.add_help_msg_back("Normally should be one of 'ALL' 'DEL' 'INS' 'DUP' 'TRA' 'INV' 'BND'");
		//l.add_option("CHROM_ID", 		'I', "Assigning a special chr_ID ['ALL', 0~9999] for output, others will be filtered out", true, "ALL"); l.set_arg_pointer_back((void *)&special_CHROM_ID);
		l.add_option("discard_decoy", 	'J', "Discard SV in decoy region, it implemented by setting a MIN_ref_length (40M), any reference shorter than it will be discard.", true, true); l.set_arg_pointer_back((void *)&discard_decoy_seq);
		l.add_help_msg_back("Besides, chr_name not start by 'c', '1' ~'9', 'X', 'Y' 'M' will be discard, and chr_ID over 26 will be discard, too");
		l.add_option("skip-N-ref", 		'N', "Skip the SV when the reference is start by N", true, true); l.set_arg_pointer_back((void *)&skip_N_ref);
		l.add_option("skip-<>-ref", 	'B', "Skip the SV the reference or the allele which is begin with '<', like <DEL> or <INS>", true, true); l.set_arg_pointer_back((void *)&skip_blank_ref_or_allele);
		l.add_help_msg_back("When not skip, the string like <INS> will be just leave Blank");
	}

	void filter_init(){
		//filter:
		if(strcmp("all", special_sample_name) == 0 || strcmp("ALL", special_sample_name) == 0)	all_sample = true;
		special_sv_type_int = SV_TYPE::get_sv_type_int(special_sv_type); if(special_sv_type_int == SV_TYPE::ALL)	all_type = true;
		//if(strcmp("all", special_CHROM_ID) == 0 || strcmp("ALL", special_CHROM_ID) == 0)		all_chrom = true;
		//else special_CHROM_ID_int = strtol(special_CHROM_ID,0,10);
	}

	bool try_filter(bcf1_t *c_r, int c_sv_type_int){
		char c_sample[100];
		if(all_sample == false){ vcf_get_sample(vcf_r.header, c_r, c_sample);if(*c_sample != 0 && strcmp(c_sample, special_sample_name) != 0) return false;	}
		if(all_type == false && special_sv_type_int != c_sv_type_int)	return false;
		//if(all_chrom == false && special_CHROM_ID_int != c_r->rid)		return false;

		//SV type check
		//if(c_sv_type_int == SV_TYPE::BND) return false;
		//if(c_sv_type_int == SV_TYPE::INV) return false;
		if(c_sv_type_int == SV_TYPE::DUP)
			if(c_r->rlen > DUP_MAX_LEN)   return false;
		return true;
	}

	void basic_SV_store(std::vector<uint8_t> &hap_seq, int SV_type, int length, uint16_t chrID_1, uint32_t bp1,  uint16_t chrID_2, uint32_t bp2, uint16_t alt_base_begin ,std::string & hap_string){
		//length check
		if(SV_type == SV_TYPE::INS || SV_type == SV_TYPE::DEL || SV_type == SV_TYPE::DUP || SV_type == SV_TYPE::INV){
			if(length < 50) return;
		}else
			length = 0;

		hap_seq.emplace_back(SV_TYPE::type_2_flag(SV_type)); //0xfe, SV flag

		SV_STORE_BASIC::store_16bit(hap_seq, alt_base_begin);

		SV_STORE_BASIC::store_32bit(hap_seq, (uint32_t)length);
		SV_STORE_BASIC::store_chrID_POS_pair(hap_seq, chrID_1, bp1);
		SV_STORE_BASIC::store_chrID_POS_pair(hap_seq, chrID_2, bp2);

		//store hap seq
		uint32_t hap_seq_len = hap_string.size();
		SV_STORE_BASIC::store_32bit(hap_seq, hap_seq_len);

		const char *hap_str = hap_string.c_str();
		for (uint i = 0; i < hap_seq_len; i++)
			hap_seq.emplace_back(hap_str[i]);
	}

	//this function check whether the reference string in "REF" field of VCF line(REF_field_STR) is same as the the reference string
	//in the reference FASTA file, when the string are not same, a WARNING will be output into STDERR
	void CHECK_REF_filed_VS_true_ref(char * REF_field_STR , int sv_ref_length_by_POS_END, int sv_ID, char * true_ref_string){
		//reference length check
		int32_t REF_field_STR_Len = strlen(REF_field_STR); //only used for reference check
		{
			if(sv_ref_length_by_POS_END != REF_field_STR_Len){
				fprintf(stderr, "Warning： reference string length in 'REF' field of VCF line not equal to SV REF length,"
						"SV of REF length %d has 'REF' filed of string [%s] @ [VCF ID: %d], ", sv_ref_length_by_POS_END, REF_field_STR, sv_ID);
				if(REF_field_STR_Len > sv_ref_length_by_POS_END){ REF_field_STR[sv_ref_length_by_POS_END] = 0; }
				fprintf(stderr, "so the reference will be set to be %s with length %d \n", REF_field_STR, sv_ref_length_by_POS_END);
				REF_field_STR_Len = sv_ref_length_by_POS_END;
			}
		}

		if(REF_field_STR[0] == 'N' || REF_field_STR[0] == 'n'){
			fprintf(stderr, "Warning , REF string is 'N' or 'n' @ [VCF ID: %d] \n", sv_ID);
		}
		else{
			//reference string check, for string not 'N'
			//printf("ori_ref: %s_%s\n", reg, ref_seq); //debug code:
			if(strncmp(REF_field_STR, true_ref_string, REF_field_STR_Len) != 0){
				char old_char = true_ref_string[REF_field_STR_Len];
				true_ref_string[REF_field_STR_Len] = 0;
				fprintf(stderr, "Warning: string in 'REF' filed is not same as the string in true reference file,\n"
						"string in 'REF' filed is %s; string in true reference is :%s  @ [VCF ID: %d] \n ", REF_field_STR, true_ref_string, sv_ID);
				true_ref_string[REF_field_STR_Len] = old_char;
			}
		}
	}

	std::vector<uint8_t> window_block_buff;
	std::vector<uint8_t> hap_seq_bin_buff;
	std::vector<uint8_t>& build_SV_wb(int SV_type, int length, uint16_t chrID_1, uint32_t bp1,  uint16_t chrID_2, uint32_t bp2, uint16_t alt_base_bg, std::string & hap_string){
		//final:
		std::vector<uint8_t> &window_block = window_block_buff;
		window_block.clear();
		//block count, 16 bit, occupied by 0 at first
		window_block.emplace_back(0);
		window_block.emplace_back(0);

		std::vector<uint8_t> &hap_seq_bin = hap_seq_bin_buff;
		hap_seq_bin.clear();

		basic_SV_store(hap_seq_bin, SV_type, length, chrID_1, bp1,  chrID_2, bp2, alt_base_bg, hap_string);

		uint32_t hap_seq_size = hap_seq_bin.size();
		xassert(hap_seq_size < 0x7fffff, "");
		if (hap_seq_size <= 127)
			window_block.emplace_back(hap_seq_size << 1);
		else {
			window_block.emplace_back(((hap_seq_size >> 16) << 1) + 1);
			window_block.emplace_back((hap_seq_size >> 8) & 0xffff);
			window_block.emplace_back((hap_seq_size) & 0xff);
		}

		uint32_t block_count = window_block.size() - 2;
		xassert(block_count < 0xffff, "");
		//if(load_region_st_ == 75511350)	fprintf(stderr, "HEAD \n");
		window_block[0] = (block_count >> 8);
		window_block[1] = (block_count & 0xff);
		//store seq detail:
		window_block.insert(window_block.end(), hap_seq_bin.begin(),
					hap_seq_bin.end());
		return window_block;
	}

	struct wb_list_item{
		uint32_t ID;
		window_block_info i;
		std::vector<uint8_t> d;

		static inline int cmp_by_position(const wb_list_item &a, const wb_list_item &b){
			if(a.i.chrID == b.i.chrID)	return a.i.region_st < b.i.region_st;
			else							return a.i.chrID < b.i.chrID;
		}
	};

	int get_wb_st_ed(int POS){
		int rg_st;
		int step_len = window_size - overlap;
		rg_st = (POS/step_len)*step_len + 1;
		if(POS - rg_st < step_len/2){
			rg_st -= step_len;
		}
		rg_st = MAX(rg_st, 0);
		return rg_st;
	}

	void run_main(){
		int cur_SV_ID = 0;
		std::vector<wb_list_item> wb_l;
		//for each sv
		while(VCF_next(&vcf_r)){//read one //load a new vcf data
			cur_SV_ID ++;
			bcf1_t *c_r = &( vcf_r.r);
			//unpack the vcf data to get the alt string
			bcf_unpack(c_r, BCF_UN_STR);

			const char * ref_chr_name = bcf_hdr_id2name(header, c_r->rid);
			std::string ref_chr_name_str(ref_chr_name);
			int chr_ID = get_chr_ID_from_string(ref_chr_name_str);

			if(begin_at_1) c_r->pos+=1;
			else c_r->pos += 2;
			int POS = c_r->pos;

			//SV format check
			char * SV_ref_in_vcf = c_r->d.allele[0];
			condition_chech((skip_blank_ref_or_allele && SV_ref_in_vcf[0] == '<'), "reference begin with : ['<']");//like <INS>
			condition_chech((skip_N_ref && SV_ref_in_vcf[0] == 'N') , "option: [skip_N_ref]");//skip BND

			if(discard_decoy_seq){
				condition_chech((faidx_seq_len(fai, ref_chr_name) < 40000000) , " option: [discard_decoy_seq]"); //40M
				char bc = ref_chr_name[0];
				condition_chech((bc != 'c' && bc != 'C' && bc != 'X' && bc != 'Y' && (bc > '9' || bc < '0')) , " option: [discard_decoy_seq]"); //40M
				//if(c_r->rid > 25) condition_chech(c_r->rid > 25  , " option: [discard_decoy_seq] when chr ID >= 25"); //40M
			}

			int load_ref_st = get_wb_st_ed(POS);
			//get load reference string region:
			int ori_ref_pos_in_load_string = POS - load_ref_st;
			int load_ref_ed = load_ref_st + (c_r->rlen - 1) + (window_size - 1);

			//int faidx_seq_len(const faidx_t *fai, const char *seq);
			//const char * ref_chr_name = faidx_iseq(fai, c_r->rid);
			//get ref region string
			char reg[1024];
			sprintf(reg, "%s:%d-%d", ref_chr_name, load_ref_st, load_ref_ed);

			//load reference string;
			int true_region_load_len = 0;
			char *ref_seq = fai_fetch(fai, reg, &true_region_load_len);

			CHECK_REF_filed_VS_true_ref( c_r->d.allele[0], c_r->rlen, cur_SV_ID - 1, ref_seq + ori_ref_pos_in_load_string);

			//get all new reference string for
			const char * REF = c_r->d.allele[0];
			int32_t REF_len = strlen(REF);
			for(uint32_t i = 1; i < c_r->n_allele; i++){
				int32_t allele_len = strlen(c_r->d.allele[i]);
				condition_chech((skip_blank_ref_or_allele && c_r->d.allele[i][0] == '<'), "allele begin with : ['<']");//like <INS>
				//SV length check
				condition_chech((c_r->rlen < minSV_len && allele_len < minSV_len), "option: [minSV_len]");

				//SV type
				char sv_type_buff[100] = "UNSET";
				vcf_get_sv_type(header, c_r, sv_type_buff);
				int sv_type_int = SV_TYPE::get_sv_type_int(sv_type_buff);
				//reset SV type:
				if(sv_type_int == SV_TYPE::UNKNOWN){
					int alt_1_len = strlen(c_r->d.allele[i]);
					if(c_r->rlen > alt_1_len + minSV_len){
						sv_type_int = SV_TYPE::DEL;
					}
					else if(c_r->rlen + minSV_len < alt_1_len){
						sv_type_int = SV_TYPE::INS;
					}
				}
				condition_chech((try_filter(c_r, sv_type_int) == false) , "[type filter]");//type filter
				 //set SV length
				int length = allele_len - REF_len;
				if(sv_type_int == SV_TYPE::DEL){
					length = -length;
				}else if(sv_type_int == SV_TYPE::INV){
					length = allele_len - 1;
				}else if(sv_type_int == SV_TYPE::TRA){
					length = 0;
				}

				//length check:
				if(length < minSV_len && sv_type_int != SV_TYPE::TRA && sv_type_int != SV_TYPE::BND){ continue; }

				uint16_t chrID_1 = 0, chrID_2 = 0;
				uint32_t bp1 = POS, bp2 = bp1 + 1;
				uint16_t alt_base_bg = 0;
				//set SV chr_ID and the two break point
				if(sv_type_int == SV_TYPE::DEL || sv_type_int == SV_TYPE::INS || sv_type_int == SV_TYPE::INV || sv_type_int == SV_TYPE::DUP){
					chrID_1 = chrID_2 = chr_ID;
					bp2 = bp1 + REF_len;
				}
				else if(sv_type_int == SV_TYPE::TRA){//TRA : todo:;
				}else{//BND : do:;
				}
				//set the hap seq
				std::string hap_seq(ref_seq);
				if(sv_type_int == SV_TYPE::DEL || SV_TYPE::INS){
					alt_base_bg = ori_ref_pos_in_load_string;
					//fprintf(stderr, "%s\n", hap_seq.c_str());
					hap_seq.erase(ori_ref_pos_in_load_string, strlen(REF));
					//fprintf(stderr, "%s\n", hap_seq.c_str());
					hap_seq.insert(ori_ref_pos_in_load_string, c_r->d.allele[i]);
					//fprintf(stderr, "%s\n", hap_seq.c_str());
				}
				else if(sv_type_int == SV_TYPE::DUP){//todo:;
				}
				else if(sv_type_int == SV_TYPE::INV){//todo:;
				}
				else if(sv_type_int == SV_TYPE::TRA){//todo:;
				}else{//BND : todo:;
				}
				//new wb
				wb_l.emplace_back();
				wb_l.back().ID = cur_SV_ID;
				//store data in wb near bp 1
				std::vector<uint8_t>& c_wb_data = build_SV_wb(sv_type_int, length, chrID_1, bp1,  chrID_2, bp2, alt_base_bg,hap_seq);
				//store wb data
				window_block_info c_wb(chr_ID, load_ref_st, load_ref_st + window_size, 0);
				std::swap(wb_l.back().i, c_wb);
				//store wb data
				std::swap(wb_l.back().d, c_wb_data);

				int load_ref_st_bp2 = get_wb_st_ed(bp2);
				if(chrID_1 != chrID_2 || load_ref_st_bp2 != load_ref_st){
					if(sv_type_int == SV_TYPE::INV){//todo:;

					}else if(sv_type_int == SV_TYPE::TRA){//todo:;

					}else if(sv_type_int == SV_TYPE::DEL){
						c_wb_data = build_SV_wb(sv_type_int, length, chrID_1, bp1, chrID_2, bp2, alt_base_bg, hap_seq);
					}
					//store wb data
					wb_l.emplace_back();
					window_block_info c_wb(chr_ID, load_ref_st_bp2, load_ref_st_bp2 + window_size, 0);
					std::swap(wb_l.back().i, c_wb);
					//store wb data
					std::swap(wb_l.back().d, c_wb_data);
				}

			}
			if(ref_seq != NULL){ free(ref_seq); ref_seq = NULL;	} 		//free reference sequence
		}
		//sort all haplotypes in SV and building index:
		std::sort(wb_l.begin(), wb_l.end(), wb_list_item::cmp_by_position);
		//store the data in the files
		std::vector<window_block_info> wb_info;
		std::vector<uint8_t> wb_data;
		uint64_t window_block_size = wb_l.size();
		wb_info.resize(window_block_size);

		uint64_t global_offset = 0;
		for(uint64_t i = 0; i < window_block_size; i++){
			std::swap(wb_info[i], wb_l[i].i);
			wb_info[i].global_offset = global_offset;
			wb_info[i].flag |= 0x1;
			global_offset += wb_l[i].d.size();
		}
		wb_data.reserve(global_offset);
		for(uint64_t i = 0; i < window_block_size; i++){
			wb_data.insert(wb_data.end(), wb_l[i].d.begin(), wb_l[i].d.end());
		}
		//dump data:
		if (wb_dump_fn != NULL) {
			FILE *dump_f = xopen(wb_dump_fn, "wb");	//equal to : fopen(wb_dump_fn, wb_dump_fn);
			CPP_vector_dump_bin(dump_f, &(wb_info[0]),
					wb_info.size() * sizeof(window_block_info));
			CPP_vector_dump_bin(dump_f, &(wb_data[0]),
					wb_data.size() * sizeof(uint8_t));
			fclose(dump_f);
			fprintf(stderr, "final_window_block_info.size : %ld \t final_window_block_buff.size %ld \n", wb_info.size(), wb_data.size());
		}
	}
};

#endif /* SV_HANDLER_HPP_ */
