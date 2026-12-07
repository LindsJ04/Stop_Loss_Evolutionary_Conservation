
import pandas as pd
from random import sample

def gene_list_creator(input_file,output_file,comparison_file):
    gene_info = pd.read_csv(input_file,sep='\t')
    
    gene_names = gene_info[gene_info.columns[1]]
    #print(gene_names)
    chr_number = gene_info[gene_info.columns[2]]
    strand_dir = gene_info[gene_info.columns[3]]
    rev_stop_codon = gene_info[gene_info.columns[6]] #This is the stop codon for reverse strands
    stop_codon_position = gene_info[gene_info.columns[7]] #This number refers to the very last spot of the nucleotide of the stop codon. This is the column for forward strand stop codons. 

    mutation_info = pd.read_csv(comparison_file,sep='\t')
    mutation_transcripts = mutation_info[mutation_info.columns[3]]

    gene_dict = {}

    #Here we will find only the NM_'s of the gene name list. 
    for nm_name in range(0,len(gene_names)):
        if 'NM_' in gene_names[nm_name]:
            
            refined_gene_name = gene_names[nm_name]

            refined_chr_number = chr_number[nm_name]

            refined_strand_dir = strand_dir[nm_name]

            refined_rev_stop_codon = rev_stop_codon[nm_name]

            refined_stop_codon_position = stop_codon_position[nm_name]

            #print(refined_stop_codon_position)

            #cleaned_chr_number = ''

            if 'fix' in refined_chr_number or 'alt' in refined_chr_number:
                pass
            
            elif 'fix' not in refined_chr_number or 'alt' not in refined_chr_number:
                cleaned_chr_number = refined_chr_number.strip()


                if refined_strand_dir == '-':
                    start_spot = int(refined_rev_stop_codon) - 21
                    stop_spot = int(refined_rev_stop_codon) + 21

                    gene_dict[refined_gene_name] = [cleaned_chr_number,start_spot,stop_spot,refined_strand_dir]

                elif refined_strand_dir == '+':
                    start_spot = int(refined_stop_codon_position) - 21
                    stop_spot = int(refined_stop_codon_position) + 21

                    gene_dict[refined_gene_name] = [cleaned_chr_number,start_spot,stop_spot,refined_strand_dir]


    comparison_transcripts = []

    for transcript_name in gene_dict.keys():
        if transcript_name not in mutation_transcripts:
            comparison_transcripts.append(transcript_name)
        
        elif transcript_name in mutation_transcripts:
            pass
    #gene_amount = len(current_gene_list)
    #random_gene_list = []
    #random_len_check = len(random_gene_list)
    #print(gene_amount)

    #while random_len_check != 1000:
        #random_number = random.randint(0,gene_amount)
        #if current_gene_list[random_number] not in random_gene_list:
            #random_gene_list.append(current_gene_list[random_number])

    tester_list = sample(comparison_transcripts,1000)

    for gene_position in tester_list:
        output_file.write(str(gene_dict[gene_position][0]))
        output_file.write('\t')
        output_file.write(str(gene_dict[gene_position][1]))
        output_file.write('\t')
        output_file.write(str(gene_dict[gene_position][2]))
        output_file.write('\t')
        output_file.write(str(gene_position))
        output_file.write('\t')
        output_file.write('100')
        output_file.write('\t')
        output_file.write(str(gene_dict[gene_position][3]))
        output_file.write('\n')

    
    output_file.close()

########################################################################################

gene_file = open('refGene_nm.txt','r')
mutation_file = open('stop_mutation_gene_strand_dir_fixed.bed','r')

non_stop_gene_list = open('non_stop_gene_strand_dir_v2.bed','w')

gene_list_creator(gene_file,non_stop_gene_list,mutation_file)

