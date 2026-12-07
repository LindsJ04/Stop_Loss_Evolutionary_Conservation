import os
import pandas as pd
import math

def extract_info(file_name,ref_file,output_file):
    stop_loss_file = pd.read_csv(file_name,sep='\t')
    
    full_names = stop_loss_file[stop_loss_file.columns[0]] #has the actual accession name that we need, needs to be extracted.
    condition = stop_loss_file[stop_loss_file.columns[13]] #has the condition that we need, only use those with stop lost and no other condition.
    #print(condition)
    #print('\n')

    gene_info = pd.read_csv(ref_file,sep='\t')
    
    gene_names = gene_info[gene_info.columns[1]]
    #print(gene_names)
    chr_number = gene_info[gene_info.columns[2]]
    strand_dir = gene_info[gene_info.columns[3]]
    rev_stop_codon = gene_info[gene_info.columns[6]] #This is the stop codon for reverse strands
    stop_codon_position = gene_info[gene_info.columns[7]] #This number refers to the very last spot of the nucleotide of the stop codon. This is the column for forward strand stop codons. 
    gene_dict = {}

    cleaned_transcripts = []

    for transcripts in full_names:
        transcript_name = ''
        for select_name in transcripts:
            if select_name != '.':
                transcript_name = transcript_name + select_name

            elif select_name == '.':
                break
        
        cleaned_transcripts.append(transcript_name)

    for overall_transcripts in range(len(gene_names)):
            
            #transcript_name = ''
            #for select_name in gene_names[overall_transcripts]:
                #if select_name != '.':
                    #transcript_name = transcript_name + select_name

                #elif select_name == '.':
                    #break
            
        if gene_names[overall_transcripts] in cleaned_transcripts:

            refined_chr_numb = chr_number[overall_transcripts]

            cleaned_chr_number = refined_chr_numb.strip()

            if 'fix' in cleaned_chr_number or 'alt' in cleaned_chr_number:
                pass

            elif 'fix' not in cleaned_chr_number:
                if strand_dir[overall_transcripts] == '-':
                    start_spot = rev_stop_codon[overall_transcripts] - 21
                    stop_spot = rev_stop_codon[overall_transcripts] + 21

                    gene_dict[gene_names[overall_transcripts]] = [cleaned_chr_number,start_spot,stop_spot,strand_dir[overall_transcripts]]

                elif strand_dir[overall_transcripts] == '+':
                    start_spot = stop_codon_position[overall_transcripts] -21
                    stop_spot = stop_codon_position[overall_transcripts] + 21
                        
                    gene_dict[gene_names[overall_transcripts]] = [cleaned_chr_number,start_spot,stop_spot,strand_dir[overall_transcripts]]

    #print(len(gene_dict.keys()))
    #print(len(cleaned_transcripts))
    for selected_transcripts in range(len(cleaned_transcripts)):        
        if 'single nucleotide variant' in condition[selected_transcripts]:
            if cleaned_transcripts[selected_transcripts] in gene_dict:
                output_file.write(str(gene_dict[cleaned_transcripts[selected_transcripts]][0]))
                output_file.write('\t')
                output_file.write(str(gene_dict[cleaned_transcripts[selected_transcripts]][1]))
                output_file.write('\t')
                output_file.write(str(gene_dict[cleaned_transcripts[selected_transcripts]][2]))
                output_file.write('\t')
                output_file.write(str(cleaned_transcripts[selected_transcripts]))
                output_file.write('\t')
                output_file.write('100')
                output_file.write('\t')
                output_file.write(str(gene_dict[cleaned_transcripts[selected_transcripts]][3]))
                output_file.write('\n')

            
    output_file.close()
    


##############################################################################################
stop_loss_file = open('clinvar_result_stop_lost.txt','r')
refgene_file = open('refGene_nm.txt','r')
mutation_output = open('stop_mutation_gene_strand_dir_fixed.bed','w')

extract_info(stop_loss_file,refgene_file,mutation_output)