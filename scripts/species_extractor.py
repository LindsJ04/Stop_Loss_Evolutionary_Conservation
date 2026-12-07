#This is a program to extract species from the maf files. 
import pandas as pd


def extraction(file_name,species_csv,score_dict,mutation_file,mutation_dictionary,no_similarity_dict):
    species_file = pd.read_csv(file_name,sep='\t',comment='#')
    species_file.to_csv(species_csv, index=False)
    species_info = pd.read_csv(species_csv,sep='\t',header=None,skiprows=1) 
    #tester_row = str(species_info.loc[1])
    species_info.loc[len(species_info.index)] = ['a score']
    #tester_row = tester_row.split()
    #print(tester_row[7])
    pd.set_option('display.max_colwidth', None) #this is to make sure you get the full sequence, otherwise it does get cutoff.

    

    species_seq_dictionary = {}
    nm_counter = 0
    #a_score = 0
    #print(species_info[0])

    #Will need to bring in the mutations right here, which nucleotide is mutating as well as the new codon.

    mutation_dataframe = pd.read_csv(mutation_file,sep='\t',header=None)
    #mutation_string = str(mutation_dataframe.loc[0,1])
    #print(mutation_string[-3:])
    current_mutation_location = 0
    possible_splice = []

    for rn in range(0,len(species_info)): #rn = row number len(species_info) len(species_info)
        
        species_row_info = str(species_info.loc[rn])
        species_row_info = species_row_info.split()
        #print(species_info.loc[rn])

     
        if 'NM_' in str(species_info.loc[rn]):
            species_seq_dictionary[species_row_info[2]] = species_row_info[7]
            
            #print(species_row_info[2])
            #print(species_row_info[7])
            nm_counter += 1
            #if 'NM_000350' in str(species_info.loc[rn]):
                #print(str(species_info.loc[rn]))
            #print(species_seq_dictionary)
        elif 'a score' not in str(species_info.loc[rn]):
            species_seq_dictionary[species_row_info[2]] = species_row_info[7]

        elif 'a score' in str(species_info.loc[rn]):
            #add the comparison part here
            species_list = list(species_seq_dictionary.keys())
            #print(species_list[0]) #This part works
            human_seq = str(species_seq_dictionary[species_list[0]])
            #human_mutation = str(mutation_dataframe.loc[current_mutation_location,1]) #Use this line for mutations when you are looking at a diseassed gene

            
    
            beg_hum_seq =''
            end_hum_seq = ''
            strand_dir = ''
            human_complete_seq = ''
            nuc_pos = 0
            nuc_pos_list = []

            pos_changed = '' 
            human_stop_codon = ''

            for complete in human_seq:
                if complete.isalpha():
                    human_complete_seq += complete
                    nuc_pos_list.append(nuc_pos)

                nuc_pos += 1
       
            human_complete_seq = human_complete_seq.upper()
            
            #print(human_seq)
            #first_stop_codon = ''.join(human_complete_seq[19:22])
            #print(first_stop_codon)
            #second_stop_codon = ''.join(human_complete_seq[18:21])
            stop_codon = ''.join(human_complete_seq[18:21])

            #print(stop_codon)
            
            if stop_codon == 'TGA' or stop_codon == 'TAG' or stop_codon == 'TAA':
                    #print('yes')
                    #print(first_stop_codon)
                    #print('first')

                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',first_stop_codon,'first','1.0','1.0']
                    beg_hum_seq = human_complete_seq[0:18]
                    end_hum_seq = human_complete_seq[21:]
                    #strand_dir += '+'

                    #pos_changed = 'first'
                    human_stop_codon = stop_codon

                    #print(beg_hum_seq)
                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',first_stop_codon,'first',human_mutation[-3:]]
                    #mutation_dictionary[(species_list[0],str(nm_counter))] = [first_stop_codon,human_mutation[-3:]]
                    
            '''elif first_stop_codon == 'TTA' or first_stop_codon == 'TCA' or first_stop_codon == 'CTA':
                    print(first_stop_codon)
                    #print('first')
                    beg_hum_seq = human_complete_seq[22:]
                    end_hum_seq = human_complete_seq[0:19]
                    strand_dir += '-'
                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',first_stop_codon,'first','1.0','1.0']

                    pos_changed = 'first'
                    human_stop_codon = first_stop_codon

                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0','TAA','first',human_mutation[-3:]]
                    #mutation_dictionary[(species_list[0],str(nm_counter))] = ['TAA',human_mutation[-3:]]

                
            if second_stop_codon == 'TAA' or second_stop_codon == 'TGA' or second_stop_codon == 'TAG':
                    print(second_stop_codon)
                    #print('second')
                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',second_stop_codon,'second','1.0','1.0']
                    beg_hum_seq = human_complete_seq[0:18]
                    end_hum_seq = human_complete_seq[21:]
                    strand_dir += '+'
                

                    pos_changed = 'second'
                    human_stop_codon = second_stop_codon

            elif second_stop_codon == 'TTA' or second_stop_codon == 'TCA' or second_stop_codon == 'CTA':
                    print(second_stop_codon)
                    #print('first')
                    beg_hum_seq = human_complete_seq[21:]
                    end_hum_seq = human_complete_seq[0:18]

                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',second_stop_codon,'second','1.0','1.0']
                    strand_dir += '-'
                    

                    pos_changed = 'second'
                    human_stop_codon = second_stop_codon

                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0','TAA','second',human_mutation[-3:]]
                    #mutation_dictionary[(species_list[0],str(nm_counter))] = ['TAA',human_mutation[-3:]]

                
            if third_stop_codon == 'TAA' or third_stop_codon == 'TGA' or third_stop_codon == 'TAG':
                    print(third_stop_codon)
                    #print('third')
                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',third_stop_codon,'third','1.0','1.0']
                    beg_hum_seq = human_complete_seq[0:17]
                    end_hum_seq = human_complete_seq[20:]
                    strand_dir += '+'

                    pos_changed = 'third'
                    human_stop_codon = third_stop_codon

            elif third_stop_codon == 'TTA' or third_stop_codon == 'CTA' or third_stop_codon == 'TCA':
                    print(third_stop_codon)
                    #score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',third_stop_codon,'third','1.0','1.0']
                    beg_hum_seq = human_complete_seq[20:]
                    end_hum_seq = human_complete_seq[0:17]
                    strand_dir += '-'

                    pos_changed = 'third'
                    human_stop_codon = third_stop_codon'''
            
           

            #else:
                #print(human_complete_seq)
            #print(beg_hum_seq)
            #print(end_hum_seq)

            #else:
                #print(species_list[0])
                #print(human_complete_seq)

            #print(human_seq[8:11])
            #print(len(end_hum_seq))

            #Here we are going to go through the human sequence, and extract the beginning sequence, before the stop codon, based on the human len, including the dashes. 
            #You need to check if they are the reverse or forward strand when doing the comparison, right now you're only grabbing one strand
            #print(len(end_hum_seq))
            #print(len(beg_hum_seq))
            nuc_count = 0
                                      

            #print(len(beg_hum_seq))
            #print(beg_comp_seq)
            #print(end_comp_seq)
            #print(species_list[0])
            #print(strand_dir)
            for mam_species in range(1,len(species_list)):

                current_animal = str(species_seq_dictionary[species_list[mam_species]])
                matching_nuc = 0
                species_seq = [] #Something is wrong right here, fix it.
                species_seq_string = ''
                #print(current_animal)

                comparative_anim_seq_full = '' #This is the full animal sequence with the same positions as the human sequence that has only nucleotides. 

                for compare_column in nuc_pos_list:
                    comparative_anim_seq_full += current_animal[compare_column]
                
                #print(human_complete_seq)
                #print(comparative_anim_seq_full)

                for seq_nuc in range(0,len(human_complete_seq)): 
                   #species_full_seq += current_animal[seq_nuc]
                   if human_complete_seq[seq_nuc] == comparative_anim_seq_full[seq_nuc]:
                       matching_nuc += 1

                   '''if current_animal[seq_nuc].isalpha():
                       species_seq.append(current_animal[seq_nuc])
                       species_seq_string += current_animal[seq_nuc]'''
 
                   
                similarity_score = matching_nuc/len(human_complete_seq)
                #print(similarity_score)
                #Here you extract the exact positions from the animal sequence (columns) that the human seq has a nucleotide in. This way the sequences match up and there are no '-' in the human seq. 
                

                #print(len(end_hum_seq))

                # 
                
                    
                if len(beg_hum_seq) > 0 and len(end_hum_seq) > 0:
                    #beg_comp_seq = ''
                    #end_comp_seq = ''

                    beg_anim_amount = 0
                    end_anim_amount = 0

                    #if strand_dir == '+':
                    beg_comp_seq = str(comparative_anim_seq_full[0:len(beg_hum_seq)])
                    end_comp_seq = str(comparative_anim_seq_full[-len(end_hum_seq):])


                    '''elif strand_dir == '-':
                        beg_comp_seq = comparative_anim_seq_full[-len(beg_hum_seq):]
                        end_comp_seq = comparative_anim_seq_full[0:len(end_hum_seq)]'''

                    #print(species_list[0])
                    #print(species_list[mam_species])
                    for nuc_anim in range(0,len(beg_comp_seq)):
                        if beg_comp_seq[nuc_anim] == beg_hum_seq[nuc_anim]:
                            beg_anim_amount += 1

                    #print(strand_dir)
                    #print(end_hum_seq)
                    #print(end_comp_seq)
                    for nuc_end in range(0,len(end_comp_seq)):
                        if end_comp_seq[nuc_end] == end_hum_seq[nuc_end]:
                            end_anim_amount += 1

                        #print(species_list[0])
                        #print(species_list[mam_species])
                        #print(human_stop_codon)
                        #print(len(beg_hum_seq))
                    beg_anim_sim = beg_anim_amount/len(beg_hum_seq)
                    end_anim_sim = end_anim_amount/len(end_hum_seq)     

                        #print(species_list[mam_species])
                        #print(beg_anim_sim)
                        #print(end_anim_sim)     

                else:
                    possible_splice.append(species_list[0]) 
                            

                if similarity_score > 0.0:
                    
                    score_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',human_stop_codon,pos_changed,'1.0','1.0']
                    score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [round(similarity_score,4),human_stop_codon,pos_changed,round(beg_anim_sim,4),round(end_anim_sim,4)]

                else: 
                    no_similarity_dict[(species_list[0],species_list[0],str(nm_counter))] = ['1.0',human_stop_codon,pos_changed,'1.0','1.0']
                    #no_similarity_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [round(similarity_score,4),human_stop_codon,pos_changed,round(beg_anim_sim,4),round(end_anim_sim,4)]
                #print(species_beg_len_needed)
                #print(species_end_len_needed)

                #04-14-2025 You need to figure out now how to assign these similarity amounts to the correct stop codon and stop codon position. 
                #Possibly just take it from the human one, then create the library, and assign the correct are for where the stop codon should be. Take into consideration that these might be
                #separated by dashes, so you'll need to combine multiple positions to make one stop codon (area)


                

                #score_dict[(species_list[0],species_list[mam_species])] = [similarity_score]
                
                #if len(beg_hum_seq) and len(end_hum_seq) > 0:
                    #print('yes')    
                '''if len(species_seq) >= 22:
                        #print('yes')
                        #print(beg_hum_seq)
                        if species_seq[19] == 'T':
                            #print('yes')
                            first_stop_codon = ''.join(species_seq[19:22])
                            #print(first_stop_codon)
                            reverse_first = ''.join(species_seq[18:21])
                            #print(reverse_first)
                            if first_stop_codon == 'TGA' or first_stop_codon == 'TAG' or first_stop_codon == 'TAA':
                                    #print('yes')
                                
                                    score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,first_stop_codon,'first',beg_anim_sim,end_anim_sim]

                                    #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,first_stop_codon,'first',human_mutation[-3:]]

                            elif first_stop_codon == 'TTA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAA','first',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAA','first',human_mutation[-3:]]
                            
                            elif first_stop_codon == 'TCA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TGA','first',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TGA','first',human_mutation[-3:]]

                            elif reverse_first == 'TTA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAA','second',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAA','second',human_mutation[-3:]]
                            
                            elif reverse_first == 'CTA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAG','second',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAG','second',human_mutation[-3:]]

                        #elif species_seq[8] != 'T':
                        elif species_seq[18] == 'T':
                            second_stop_codon = ''.join(species_seq[18:21])
                            reverse_second = ''.join(species_seq[17:20]) 

                            if second_stop_codon == 'TAA' or second_stop_codon == 'TGA' or second_stop_codon == 'TAG':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,second_stop_codon,'second',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,second_stop_codon,'second',human_mutation[-3:]]

                            elif second_stop_codon == 'TCA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TGA','second',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TGA','second',human_mutation[-3:]]

                            elif reverse_second == 'TTA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAA','third',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAA','third',human_mutation[-3:]]

                            elif reverse_second == 'CTA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAG','third',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TAG','third',human_mutation[-3:]]

                        #elif species_seq[7] != 'T':
                        elif species_seq[17] == 'T':
                            third_stop_codon = ''.join(species_seq[17:20])
    
                            if third_stop_codon == 'TAA' or third_stop_codon == 'TGA' or third_stop_codon == 'TAG':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,third_stop_codon,'third',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,third_stop_codon,'third',human_mutation[-3:]]

                            elif third_stop_codon == 'TCA':

                                score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TGA','third',beg_anim_sim,end_anim_sim]

                                #score_dict[(species_list[0],species_list[mam_species],str(nm_counter))] = [similarity_score,'TGA','third',human_mutation[-3:]]'''
                        

                    
                 
                #matching_nuc = 0
                #species_seq = []
            current_human_length = 0
            #print(beg_hum_seq)
            
            #print(len(beg_anim_seq))
            #print(len(beg_hum_seq))
            
        
            #current_mutation_location += 1
            #a_score += 1'''
            #print(species_seq_dictionary)
            species_seq_dictionary = {}

    
    #print(len(possible_splice))
    #print(species_seq_dictionary.keys())
    #Two things above work'''
     
def codon_mutation(clin_file,score_dict, mutation_dict): #This function is meant to extract the information about what the stop codon is mutating into.
    #Here you will extract the mutation of one nucleotide in the stop codon and what it changes into. 
    stop_loss_names = pd.read_csv('clinvar_result_stop_lost.txt',sep='\t') #Read it into a dataframe to make it easier to extract the columns with the specific info that you need. 

    full_names = stop_loss_names[stop_loss_names.columns[0]] #This column that is being extracted has the information in regards to the specific nucleotide
    


##########################################################
species_file = open('stop_mutation_gene_strand_dir.maf','r') #non_stop_loss_snp_20nuc.maf  non_stop_loss_snp_20nuc.maf stop_mutation_gene_strand_dir.maf non_stop_gene_strand_forward.maf
easier_species_file = 'stop_mutation_gene_strand_dir.txt'
mutation_changes = open('non_stop_loss_mutation_changes_extended_20nuc.txt','r')
 
refgene_file = open('refGene_nm.txt','r') #refGene file will allow us to tell which direction that the gene is going, which should make it easier to figure out what the stop codon should be and it's location.


seq_score_dict = {}
mutation_dict = {}
no_similarity_dictionary = {}
extraction(species_file,easier_species_file,seq_score_dict,mutation_changes,mutation_dict,no_similarity_dictionary)

#no_sim_list = set(seq_score_dict.keys())
#print(len(no_sim_list))

outfile = open('stop_mutation_gene_strand_dir_outfile.txt','w')

selected_species_list = list(seq_score_dict.keys())

transcript_counter = 0
for tester_species in selected_species_list:
    if 'NM_' in tester_species[1]:
        transcript_counter += 1
    #print('\n')

#print(transcript_counter)

#for tester_species in selected_species_list:
    #print(tester_species[2])

for selected_species in selected_species_list:
    if len(seq_score_dict[selected_species]) == 5:
        if selected_species != selected_species_list[-1]:
            outfile.write(str(selected_species[0]))
            outfile.write('\t')
            outfile.write(str(selected_species[1]))
            outfile.write('\t')
            outfile.write(str(selected_species[2])) #Move the round method to the actual numbers created by the equation earlier on. 
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][0]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][1]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][2]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][3]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][4]))
            #outfile.write('\t')
            #outfile.write(str(seq_score_dict[selected_species][3]))
            outfile.write('\n')

        if selected_species == selected_species_list[-1]:
            outfile.write(str(selected_species[0]))
            outfile.write('\t')
            outfile.write(str(selected_species[1]))
            outfile.write('\t')
            outfile.write(str(selected_species[2]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][0]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][1]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][2]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][3]))
            outfile.write('\t')
            outfile.write(str(seq_score_dict[selected_species][4]))
    else:
        pass


outfile.close()

#mutation_outfile = open('non_stop_codon_to_new_codon_extended_20nuc.txt','w')

'''mutation_list = list(mutation_dict.keys())

for mutations in mutation_list:
    if mutations != mutation_list[-1]:
        mutation_outfile.write(str(mutations[0]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutations[1]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutation_dict[mutations][0]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutation_dict[mutations][1]))
        mutation_outfile.write('\n')

    if mutations == mutation_list[-1]:
        mutation_outfile.write(str(mutations[0]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutations[1]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutation_dict[mutations][0]))
        mutation_outfile.write('\t')
        mutation_outfile.write(str(mutation_dict[mutations][1]))

mutation_outfile.close()'''
