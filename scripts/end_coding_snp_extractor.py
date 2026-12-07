import pandas as pd
from random import sample

def info_extract(info_file,compare_file,output_file):
    snp_df = pd.read_csv(info_file,sep='\t',header=None)
    
    chr_list = snp_df.iloc[:,1].tolist()
    nuc_position = snp_df.iloc[:,3].tolist()
    gene_id = snp_df.iloc[:,5].tolist()
    changed_nuc_pos = snp_df.iloc[:,6].tolist()
    new_nuc = snp_df.iloc[:,9].tolist()
    new_codon = snp_df.iloc[:,10].tolist()

    mutated_snp_df = pd.read_csv(compare_file,sep='\t',header=None)

    mutated_gene_list = mutated_snp_df.iloc[:,3]

    snp_dict = {}

    for snp_position in range(0,len(nuc_position)):
        if nuc_position[snp_position] not in snp_dict.keys() and gene_id[snp_position] not in mutated_gene_list:
            start_pos = int(nuc_position[snp_position]) - 20
            end_pos = int(nuc_position[snp_position]) + 20
            snp_dict[nuc_position[snp_position]] = [chr_list[snp_position],start_pos,end_pos,gene_id[snp_position],changed_nuc_pos[snp_position],new_nuc[snp_position],new_codon[snp_position]]
        
        else:
            pass


    key_list = list(snp_dict.keys())

    tester_list = sample(key_list,1000)

    #print(snp_dict.keys())
    #unique_list = list(set(nuc_position))
    #print(snp_dict[70007])
    
    print(len(tester_list))
    for new_bed in range(0,len(tester_list)):
        #print(snp_dict[key_list[new_bed]])
        output_file.write(str(snp_dict[tester_list[new_bed]][0]))
        output_file.write('\t')
        output_file.write(str(snp_dict[tester_list[new_bed]][1]))
        output_file.write('\t')
        output_file.write(str(snp_dict[tester_list[new_bed]][2]))
        output_file.write('\t')
        output_file.write(str(snp_dict[tester_list[new_bed]][3]))
        output_file.write('\t')
        output_file.write(str('100'))
        output_file.write('\t')
        output_file.write('.')
        output_file.write('\n')

    output_file.close()


            
    

##################################################################################################################
info_file = open('stop_loss_nm.txt','r')
output_file = open('non_stop_loss_snp_20nuc.bed','w')
mutated_file = open('../stop_loss_bed_results_extended_20nuc.bed')

info_extract(info_file,mutated_file,output_file)
