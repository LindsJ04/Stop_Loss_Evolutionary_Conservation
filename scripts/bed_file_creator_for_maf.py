#You can use this for BED files or to just create other files that require things from the main overall file with information. 
import os
import pandas as pd
import math
#import gtfparse

def extract_info(file_name,out_dictionary,refgene_file): 
 stop_loss_names = pd.read_csv(file_name,sep='\t')
 #refgene_info = pd.read_csv(refgene_file,sep='\t')
 #stop_loss_names = stop_loss_names.iloc[0:1000]
 #print(stop_loss_names)
 #ref_gene_names = refgene_info[refgene_info.columns[8]].tolist()
 #ref_gene_strand = refgene_info[refgene_info.columns[6]].tolist()
 #print(stop_loss_names.iloc[:,13])
 #Here we are going to grab the name (NM_)
 full_names = stop_loss_names[stop_loss_names.columns[0]]
 chr_numbers = stop_loss_names[stop_loss_names.columns[7]]
 start_stop = stop_loss_names[stop_loss_names.columns[8]]
 variant = stop_loss_names[stop_loss_names.columns[13]]
 #print(start_stop)
 #refgenes_names_checked = ref_gene_names[0].split()
 #print(refgenes_names_checked)
 transcript_id_list = []
 transcript_strand_list = []

 '''for refgene_position in range(len(ref_gene_names)):
     if 'transcript_id' in ref_gene_names[refgene_position]:
       #print('working')
       ref_gene_line = ref_gene_names[refgene_position]
       transcript_id = ref_gene_line.split()
       transcript_id = transcript_id[3]
       if "NM_" in transcript_id:
          #print(transcript_id[1])
          #transcript_id = transcript_id.replace('transcript_id','')
          transcript_id = transcript_id.replace('"','')
          transcript_id = transcript_id.replace(';','')
          transcript_id = transcript_id.replace(' ','')
          if transcript_id not in transcript_id_list:
             #print(transcript_id)
             transcript_id_list.append(transcript_id)
             transcript_strand_list.append(ref_gene_strand[refgene_position])
 #print(len(transcript_id_list))
 #print(len(transcript_strand_list))'''

 for position in range(len(full_names)):
   gene_name = ''
   chrom = 'chr' + str(chr_numbers[position])
   start = 0
   stop = 0
   direction = ''

   #print(position)
   for gaining in full_names[position]:
     #print(gaining)
     
     if gaining != '.':
         gene_name = gene_name + gaining

     elif gaining == '.':
         break
   
   mutation_spot = 0
   mutation_amino = ''
   for mutation in range(0,len(full_names[position])):
     if full_names[position][mutation] == '>':
         mutation_spot = mutation
         #mutation_change = full_names[position][mutation]
     elif full_names[position][mutation:mutation+2] == 'p.':
         #print(full_names[position][mutation+2:-1])
         mutation_amino = full_names[position][mutation+2:-1]

   start_mutation = mutation_spot - 1
   stop_mutation = mutation_spot + 2
   mutation_change = full_names[position][start_mutation:stop_mutation]
   
   #print(mutation_change)
   #for number in start_stop[position]: #Does not work currently
   

   numbers = [int(i) for i in str(start_stop[position]).split() if i.isdigit()]
   #print(numbers)
     
   if len(numbers) < 2: #Check to see if there are two numbers because some variants are not frame shifted and only offer one number. 
     start = numbers[0] - 20
     stop = numbers[0] + 20
     #print(stop)

   elif len(numbers) == 2:
     start = numbers[0] - 20
     stop = numbers[1] + 20
     #print(number)
    #print(start)
    
   #finding the strand of the gene
   '''if gene_name in transcript_id_list:
      refgene_index = transcript_id_list.index(gene_name)
      direction += str(transcript_strand_list[refgene_index])
      #print(gene_name)'''

   if 'N' in gene_name:
     #print(gene_name)
     if variant[position] == 'single nucleotide variant':
         #if 'Ter' in mutation_amino:
             mutation_change == mutation_change[-3:]
             #print(mutation_amino)
             out_dictionary[(gene_name,chrom,mutation_amino)] = [start,stop,mutation_change]
             #print(gene_name)
             #print(mutation)
             #print(start)
     #out_dictionary[(gene_name,chrom)].append(int(stop))'''

 #print(transcript_id_list)
 

#Using this function should take all three stop codons and be able to make a table from the TPMs and GC% content which will allow for any plots to extract this data easier. 
###########################################################################################
gene_stop_results = open('clinvar_result_stop_lost.txt','r')
refgene_file = open('refGene_nm.txt','r') #hg38.refGene.gtf

stop_loss_dict = {}

#stop_loss_names = pd.read_csv(gene_stop_results,sep='\t',low_memory=True)

#num_cols = stop_loss_names[stop_loss_names.columns[8]]

#full_names = stop_loss_names[stop_loss_names.columns[0]]

#start_stop = stop_loss_names[stop_loss_names.columns[8]]

#print(stop_loss_names.iloc[239957])

#tester_outfile = open('non_stop_lost_genes_start.txt','w')

'''for row_len in range(0,len(num_cols)):
    tester_outfile.write(str(num_cols[row_len]))
    tester_outfile.write('\t')
    tester_outfile.write(str(full_names[row_len]))
    tester_outfile.write('\t')
    tester_outfile.write(str(start_stop[row_len]))
    tester_outfile.write('\n')

tester_outfile.close()'''

extract_info(gene_stop_results,stop_loss_dict,refgene_file)

key_list = list(stop_loss_dict.keys())
#print(len(key_list))
#print(key_list[0][0])
outfile = open('non_stop_loss_bed_results_extended_20nuc.bed','w')
mutation_outfile = open('non_stop_loss_mutation_changes_extended_20nuc.txt','w')
#print(len(stop_loss_dict.keys()))
#print(stop_loss_dict['NM_001605','chr16'])
#print(key_list[0][1])
#print(stop_loss_dict[key_list[0]][1])

for mutation_gene in key_list:
    if mutation_gene != key_list[-1]:
        mutation_outfile.write(str(mutation_gene[0]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutation_gene[2]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(stop_loss_dict[mutation_gene][2]))
        mutation_outfile.write('\n')
    elif mutation_gene == key_list[-1]:
        mutation_outfile.write(str(mutation_gene[0]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutation_gene[2]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(stop_loss_dict[mutation_gene][2]))
        
mutation_outfile.close()

for sub_ident in key_list:
      if sub_ident != key_list[-1]:
        outfile.write(str(sub_ident[1]))#Chr`
        outfile.write('\t')
        outfile.write(str(stop_loss_dict[sub_ident][0])) #Start
        outfile.write('\t')
        outfile.write(str(stop_loss_dict[sub_ident][1])) #Stop
        outfile.write('\t')
        outfile.write(str(sub_ident[0]))
        outfile.write('\t')
        outfile.write(str(100))
        outfile.write('\t')
        outfile.write('.') #Direction
        outfile.write('\n')
  
      else:
        outfile.write('\n')
        outfile.write(str(sub_ident[1]))
        outfile.write('\t')
        outfile.write(str(stop_loss_dict[sub_ident][0]))
        outfile.write('\t')
        outfile.write(str(stop_loss_dict[sub_ident][1]))
        outfile.write('\t')
        outfile.write(str(sub_ident[0]))
        outfile.write('\t')
        outfile.write(str(100))
        outfile.write('\t')
        outfile.write('.')
outfile.close()

