import pandas as pd

def phastcon_analyzer(file_name,ref_gene,bed_file,outfile):
    #Here we are separating all the chromosomes into a dataframe to use for later on and making it quicker work. 
    bed_info = pd.read_csv(bed_file,sep='\t',header=None)
    ref_info = pd.read_csv(ref_gene,sep='\t',header=None)

    chr1_list = []
    chr2_list = []

    for row_chr in range(len(bed_info)):
        transcript_chr = str(bed_info.iloc[row_chr,0])
        transcript_chr = transcript_chr.strip()

        if transcript_chr == 'chr1':
            chr1_list.append(bed_info.iloc[row_chr,:])

        elif transcript_chr == 'chr2':
            chr2_list.append(bed_info.iloc[row_chr,:])
        else:
            pass

    chr1_info = pd.DataFrame(chr1_list)   
    chr2_info = pd.DataFrame(chr2_list)
    #print(len(chr1_info)) #Works 


    chr3_info = bed_info[bed_info[0].str.contains('chr3')]
    chr4_info = bed_info[bed_info[0].str.contains('chr4')]
    chr5_info = bed_info[bed_info[0].str.contains('chr5')]
    chr6_info = bed_info[bed_info[0].str.contains('chr6')]
    chr7_info = bed_info[bed_info[0].str.contains('chr7')]
    chr8_info = bed_info[bed_info[0].str.contains('chr8')]
    chr9_info = bed_info[bed_info[0].str.contains('chr9')]
    chr10_info = bed_info[bed_info[0].str.contains('chr10')]
    chr11_info = bed_info[bed_info[0].str.contains('chr11')]
    chr12_info = bed_info[bed_info[0].str.contains('chr12')]
    chr13_info = bed_info[bed_info[0].str.contains('chr13')]
    chr14_info = bed_info[bed_info[0].str.contains('chr14')]
    chr15_info = bed_info[bed_info[0].str.contains('chr15')]
    chr16_info = bed_info[bed_info[0].str.contains('chr16')]
    chr17_info = bed_info[bed_info[0].str.contains('chr17')]
    chr18_info = bed_info[bed_info[0].str.contains('chr18')]
    chr19_info = bed_info[bed_info[0].str.contains('chr19')]
    chr20_info = bed_info[bed_info[0].str.contains('chr20')]
    chr21_info = bed_info[bed_info[0].str.contains('chr21')]
    chr22_info = bed_info[bed_info[0].str.contains('chr22')]
    chrX_info = bed_info[bed_info[0].str.contains('chrX')]
    chrY_info = bed_info[bed_info[0].str.contains('chrY')]
    
    #print(len(chr8_info))

    chr_list = [chr1_info,chr2_info,chr3_info,chr4_info,chr5_info,chr6_info,chr7_info,chr8_info,chr9_info,chr10_info,chr11_info,chr12_info,chr13_info,chr14_info,chr15_info,chr16_info,
    chr17_info,chr18_info,chr19_info,chr20_info,chr21_info,chr22_info,chrX_info,chrY_info]

    #Here I will create a for loop to read through both lists (chr_list and phastcon_order), so that they can compare the same info to the correct file. 
    
    #For now just go file by file slowly as we don't know if running all the files at once will crash the system. 07/21/2025
    
    chr_impo = file_name #import of the phastcon scores
    chr_impo = chr_impo.readlines() #Reading the score file line by line

    chr_loc_dict = {} #This will be the dictionary that holds all the chromosome information for location [the key for the nucloetide location] and phastcon score [Value]
    transcript_conservation_dict = {}

    exon_dict = {}#This will be the dictionary to hold all the exons for each transcript.

    phastcons_scores = []
    start_counter = 0
    section_start = 0
    for start_place in chr_impo:
        
        if 'start' in start_place:
            
            #section_step = 0
            start_line = start_place.split()
            start_number = start_line[2].replace('start=','')
            start_number = int(start_number)
            chr_step = start_line[3].replace('step=','')
            chr_step = int(chr_step)
            section_start = start_number
            #print(chr_step)

            next_end = start_number - len(phastcons_scores)

            for phastcon_pos in range(len(phastcons_scores),start_number):
                phastcons_scores.append(0)

        
        else:
            
            phastcon_score = start_place.strip()
            phastcons_scores.append(phastcon_score)
            #chr_loc_dict[section_start] = phastcon_score
            #section_start += 1
            

    #print(chr_loc_dict[38319]) #Works
    
    #outfile.write('transcript')
    #outfile.write('\t')
    #outfile.write('location')
    #outfile.write('\t')
    #outfile.write('direction')
    #outfile.write('\t')
    #outfile.write('cds phastcons average')
    #outfile.write('\t')
    #outfile.write('utr phastcons average')
    #outfile.write('\n') 
    #print(phastcons_scores[248938628])
    choosen_chr = chrY_info #Change the chromosome being used here. 
    #print(len(choosen_chr))
    #print(ref_info[1])

    for transcript_row in range(len(choosen_chr)):
        transcript_info = choosen_chr.iloc[transcript_row,1] #Extract the 1st column then add 21 to get the location of where the stop codon should be.
        transcript_end = transcript_info + 21
        transcript_direction = choosen_chr.iloc[transcript_row,5] #Use the 5th column to find which direction the strand is going, this will assist in deciding which locations need to be extracted
        transcript_name = choosen_chr.iloc[transcript_row,3]
        transcript_name = transcript_name.strip() #This is the transcript name
        nuc_distance = 21
        if transcript_direction == '-':
            #For here we need to create the dictionary that has the transript name, and exon number along with it's exon start and end. 
            
            current_transcript = ref_info[ref_info[1].str.contains(transcript_name)] #This will contain all the rows with the current transcript name that we are looking for. 
            for current_info in range(len(current_transcript)):
                current_chr = str(current_transcript.iloc[current_info,2])#This will show the current chromosome.
                #print(current_chr)
                if 'fix' in current_chr or 'alt' in current_chr:
                    pass
                else:
                    #exon_amount = int(current_transcript.iloc[current_info,8]) #This is to find the amount/quantity of exons are in the transcript. 
                    exon_list_start = current_transcript.iloc[current_info,10]
                    exon_list_start = exon_list_start.split(',')
                    exon_list_start = [x for x in exon_list_start if x.strip()]

                    exon_list_end = current_transcript.iloc[current_info,9]
                    exon_list_end = exon_list_end.split(',')
                    exon_list_end = [x for x in exon_list_end if x.strip()]
                    
                    #print(exon_list_start)
                    #print(exon_list_end)

                    chr_loc_dict[transcript_name] = []

                    reverse_cds_phastcons_amount = 0
                    reverse_utr_phastcons_amount = 0


                    for current_exon in range(1,(len(exon_list_end)+1)):
                        exon_dict[(transcript_name,current_exon)] = [int(exon_list_start[-current_exon]),int(exon_list_end[-current_exon])]

                    for current_exon in range(1,(len(exon_list_end)+1)):
                        if int(transcript_end) <= exon_dict[(transcript_name,current_exon)][0] and int(transcript_end) >= exon_dict[(transcript_name,current_exon)][1]:
                            #print(exon_dict[(transcript_name,current_exon)])
                            cds_end = exon_dict[(transcript_name,current_exon)][0] - (int(transcript_end) + 3)
                            utr_end = (int(transcript_end) + 1) - exon_dict[(transcript_name,current_exon)][1] 
                            #print(transcript_name)

                            if cds_end >= nuc_distance:
                                #print('works')
                                nucs_in_cds = int(transcript_end) + 4 + nuc_distance
                                cds_stop = int(transcript_end) + 4
                                #print(transcript_name)
                                #print(nucs_in_cds)
                                #print(cds_stop)
                                for rev_cds in range(cds_stop,nucs_in_cds):
                                    
                                    chr_loc_dict[transcript_name].append(rev_cds)
                                    #print(phastcons_scores[rev_cds])
                                    reverse_cds_phastcons_amount += float(phastcons_scores[rev_cds]) 
                                    #print(float(phastcons_scores[rev_cds]))
                            

                            elif cds_end < nuc_distance:
                                leftover_distance = nuc_distance - cds_end
                                #print(transcript_name)
                                #print(cds_end)
                                previous_transcript = current_exon
                                cds_stop = int(transcript_end) + 4
                                nucs_in_cds = exon_dict[(transcript_name,current_exon)][0] + 1 
                                for cds_nuc in range(cds_stop,nucs_in_cds):
                                    #print(cds_nuc)
                                    chr_loc_dict[transcript_name].append(cds_nuc)
                                    reverse_cds_phastcons_amount += float(phastcons_scores[cds_nuc])
                                    #print(float(phastcons_scores[cds_nuc]))

                                
                                for cds_next_exon in range(1,current_exon):
                                    current_distance = exon_dict[(transcript_name,(current_exon - cds_next_exon))][0] - exon_dict[(transcript_name,(current_exon - cds_next_exon))][1]

                                    if current_distance >= leftover_distance:
                                        former_exon_stop = exon_dict[(transcript_name,(current_exon - cds_next_exon))][1] + leftover_distance + 1
                                        #print(leftover_distance)
                                        #print(exon_dict[(transcript_name,(current_exon - cds_next_exon))][1])
                                        for extended_cds in range((exon_dict[(transcript_name,(current_exon - cds_next_exon))][1]+1),former_exon_stop):
                                            #print(extended_cds)
                                            chr_loc_dict[transcript_name].append(extended_cds)
                                            reverse_cds_phastcons_amount += float(phastcons_scores[extended_cds])
                                            #print(float(phastcons_scores[extended_cds]))
                                            
                                        break
                                    elif current_distance < leftover_distance:
                                        previous_exon_distance = exon_dict[(transcript_name,(current_exon - cds_next_exon))][0] - exon_dict[(transcript_name,(current_exon - cds_next_exon))][1]
                                        for extended_cds in range(exon_dict[(transcript_name,(current_exon - cds_next_exon))][1],(exon_dict[(transcript_name,(current_exon - cds_next_exon))][0]+1)):
                                            #print(extended_cds)
                                            chr_loc_dict[transcript_name].append(extended_cds)
                                            reverse_cds_phastcons_amount += float(phastcons_scores[extended_cds])
                                            #print(float(phastcons_scores[extended_cds]))

                                        leftover_distance = leftover_distance - previous_exon_distance

                            #print('Now UTR')     
                            if utr_end >= nuc_distance:
                                nucs_in_utr = int(transcript_end) - nuc_distance +1 #This one has to be added to keep the correct distance
                                #print(transcript_name)
                                #print(nucs_in_utr)
                                #print(transcript_end)
                                for utr_nucs in range(nucs_in_utr,(int(transcript_end)+1)):
                                    #print(utr_nucs)
                                    chr_loc_dict[transcript_name].append(utr_nucs)
                                    reverse_utr_phastcons_amount += float(phastcons_scores[utr_nucs])
                                    #print(float(phastcons_scores[utr_nucs]))
                                
                            elif utr_end < nuc_distance:
                                #print(transcript_name)
                                #print(utr_end)
                                #print(nuc_distance)
                                #for utr_nuc in range((utr_end),int(transcript_end)): #Don't use this for loop
                                    #print(utr_nuc)
                                    
                                    
                                if len(exon_list_end) > current_exon:
                                    leftover_utr = (int(transcript_end) + 1) - exon_dict[(transcript_name,current_exon)][1]
                                    leftover_utr = nuc_distance - leftover_utr
                                    #print(transcript_name)
                                    for present_exon in range((exon_dict[(transcript_name,(current_exon))][1]+1),(int(transcript_end)+1)):
                                        #print(present_exon)
                                        chr_loc_dict[transcript_name].append(present_exon)
                                        reverse_utr_phastcons_amount += float(phastcons_scores[present_exon])
                                        #print(float(phastcons_scores[present_exon]))

                                    stop_codon_exon = current_exon +1
                                    
                                    for next_exon in range(stop_codon_exon, (len(exon_list_end)+1)): #Here we will go through the last of the exons until we have reached the nucleotide amount needed or until we run 
                                    #out of exons to keep going. 
                                        next_nucs_avail = exon_dict[(transcript_name,(next_exon))][0] - exon_dict[(transcript_name,(next_exon))][1]
                                        if next_nucs_avail >= leftover_utr:
                                            finished_utr = exon_dict[(transcript_name,(next_exon))][0] - leftover_utr
                                            for end_utr in range(finished_utr,(exon_dict[(transcript_name,(next_exon))][0] + 1)):
                                                #print(end_utr)
                                                chr_loc_dict[transcript_name].append(end_utr)
                                                reverse_utr_phastcons_amount += float(phastcons_scores[end_utr])
                                                #print(float(phastcons_scores[end_utr]))
                                                
                                            break
                                        
                                        elif next_nucs_avail < leftover_utr:
                                            
                                            for end_utr in range(exon_dict[(transcript_name,(next_exon))][0],exon_dict[(transcript_name,(next_exon))][1]):
                                                #print(end_utr)
                                                chr_loc_dict[transcript_name].append(end_utr)
                                                reverse_utr_phastcons_amount += float(phastcons_scores[end_utr])
                                                #print(float(phastcons_scores[end_utr]))
                                            leftover_utr = leftover_utr - next_nucs_avail

                                    
                                elif len(exon_list_end) > current_exon:
                                    #Here we will need to add the zeros since the UTR is short.
                                    for only_avail in range((exon_dict[(transcript_name,(current_exon))][1]+1),(int(transcript_end)+1)):
                                        #print(only_avail)
                                        chr_loc_dict[transcript_name].append(only_avail)
                                        reverse_utr_phastcons_amount += float(phastcons_scores[only_avail])
                                        #print(float(phastcons_scores[only_avail]))


                            reverse_cds_phastcons_average = reverse_cds_phastcons_amount/nuc_distance #will need to put these into an outfile to go into R.
                            reverse_utr_phastcons_average = reverse_utr_phastcons_amount/nuc_distance 

                            #print(reverse_cds_phastcons_amount)
                            #print(reverse_utr_phastcons_amount)

                            transcript_conservation_dict[transcript_name] = [float(reverse_cds_phastcons_average),float(reverse_utr_phastcons_average)]

                            #print(transcript_conservation_dict[transcript_name])

                            #print(chr_loc_dict)
                    '''print(transcript_name)
                        print('\t')
                        print(current_exon)
                        print('\t')
                        print(exon_dict[(transcript_name,current_exon)])
                        print('\n')'''
                    
                    
                    #print(exon_list)'''


            '''transcript_stop_end_utr = int(transcript_end) - 20
            #transcript_stop_middle = int(transcript_end) + 2
            transcript_stop_front_utr = int(transcript_end) + 1

            transcript_cds_beg = int(transcript_end) + 4
            transcript_cds_end = int(transcript_end) + 25
            #Make a range to pick up every spot that the 3'UTR nucleotide is in, if the number is not there, then skip it. Use an 'if in'. 
            phastcon_utr_total = 0
            utr_length = 0
            for nuc in range(transcript_stop_end_utr,transcript_stop_front_utr): #This goes from the range of 21 out from the stop codon to the utr, and we're going to check if these are
                #in the range of the keys to work. If the number is not in the dict keys then it is not an exon number. 
                if nuc in chr_loc_dict.keys():
                   phastcon_utr_total +=  float(chr_loc_dict[nuc]) #Grabbing the phastcons score from these locations.
                   utr_length += 1 #keeping track of how many phastcons scores were used. 

            phastcon_cds_total = 0
            cds_length = 0
            for nuc_cds in range(transcript_cds_beg,transcript_cds_end): #This is the information from the CDS region. 
                if nuc_cds in chr_loc_dict.keys():
                    phastcon_cds_total += float(chr_loc_dict[nuc_cds])
                    cds_length += 1

            utr_phastcons_average = phastcon_utr_total/utr_length #Make sure that these are in int() format and not str()
            utr_phastcons_average = round(utr_phastcons_average,3)

            cds_phastcons_average = phastcon_cds_total/cds_length
            cds_phastcons_average = round(cds_phastcons_average,3)

            outfile.write(str(transcript_name))
            outfile.write('\t')
            outfile.write(str(transcript_end))
            outfile.write('\t')
            outfile.write(str(transcript_direction))
            outfile.write('\t')
            outfile.write(str(cds_phastcons_average))
            outfile.write('\t')
            outfile.write(str(utr_phastcons_average))
            outfile.write('\n')'''

        elif transcript_direction == '+':
            current_transcript = ref_info[ref_info[1].str.contains(transcript_name)] #This will contain all the rows with the current transcript name that we are looking for. 
            for current_info in range(len(current_transcript)):
                current_chr = str(current_transcript.iloc[current_info,2])#This will show the current chromosome.
                #print(current_chr)
                if 'fix' in current_chr or 'alt' in current_chr:
                    pass
                else:
                    #exon_amount = int(current_transcript.iloc[current_info,8]) #This is to find the amount/quantity of exons are in the transcript. 
                    exon_list_start = current_transcript.iloc[current_info,9]
                    exon_list_start = exon_list_start.split(',')
                    exon_list_start = [x for x in exon_list_start if x.strip()]

                    exon_list_end = current_transcript.iloc[current_info,10]
                    exon_list_end = exon_list_end.split(',')
                    exon_list_end = [x for x in exon_list_end if x.strip()]
                    
                    chr_loc_dict[transcript_name] = []

                    forward_cds_phastcons_amount = 0
                    forward_utr_phastcons_amount = 0

                    for current_exon in range(0,(len(exon_list_end))):
                        exon_dict[(transcript_name,(current_exon+1))] = [int(exon_list_start[current_exon]),int(exon_list_end[current_exon])]

                    for current_exon in range(0,(len(exon_list_end))):
                    
                        if int(transcript_end) >= exon_dict[(transcript_name,(current_exon+1))][0] and int(transcript_end) <= exon_dict[(transcript_name,(current_exon+1))][1]:
                            #print('works')
                            cds_end = (int(transcript_end) - 2) - exon_dict[(transcript_name,(current_exon+1))][0]
                            utr_end = exon_dict[(transcript_name,(current_exon+1))][1] - int(transcript_end)
                            #print(transcript_name)
                            if cds_end >= nuc_distance:
                                #print(transcript_name)
                                nucs_in_cds = int(transcript_end) - 2 - nuc_distance
                                cds_stop = int(transcript_end) - 2 #Leave this as a -2 because when in the for loop, this will stop at the correct nucleotide position. 
                                #Print out the dictionary of these exons for a specific transcript to make sure they work. 
                                #print(nucs_in_cds)
                                #print(cds_stop)
                                for cds_nuc in range(nucs_in_cds,cds_stop):
                                    #print(cds_nuc)  
                                    chr_loc_dict[transcript_name].append(cds_nuc)
                                    forward_cds_phastcons_amount += float(phastcons_scores[cds_nuc])
                                    #print(float(phastcons_scores[cds_nuc]))
                                #print(cds_end)

                            elif cds_end < nuc_distance:
                                leftover_distance = nuc_distance - cds_end
                                #print(transcript_name)
                                previous_transcript = current_exon
                                cds_stop = int(transcript_end) - 2
                                
                                for current_cds_exon in range((exon_dict[(transcript_name,(current_exon+1))][0]+1),cds_stop):
                                    #print(current_cds_exon)
                                    chr_loc_dict[transcript_name].append(current_cds_exon)
                                    forward_cds_phastcons_amount += float(phastcons_scores[current_cds_exon])
                                    #print(float(phastcons_scores[current_cds_exon]))

                                    
                                for former_exons in range(0,(current_exon)):
                                    current_distance = exon_dict[(transcript_name,(current_exon - former_exons))][1] - exon_dict[(transcript_name,(current_exon - former_exons))][0]
                                        
                                    if current_distance >= leftover_distance:
                                        former_exon_stop = exon_dict[(transcript_name,(current_exon - former_exons))][1] - leftover_distance
                                        for extended_cds in range(former_exon_stop,(exon_dict[(transcript_name,(current_exon - former_exons))][1]+1)):
                                            #print(extended_cds)
                                            chr_loc_dict[transcript_name].append(extended_cds)
                                            forward_cds_phastcons_amount += float(phastcons_scores[extended_cds])
                                            #print(float(phastcons_scores[extended_cds]))
                                            
                                        break
                                    elif current_distance < leftover_distance:
                                        previous_exon_distance = exon_dict[(transcript_name,(current_exon - former_exons))][1] - exon_dict[(transcript_name,(current_exon - former_exons))][0]
                                        for extended_cds in range(exon_dict[(transcript_name,(current_exon - former_exons))][0],(exon_dict[(transcript_name,(current_exon - former_exons))][1]+1)):
                                            #print(extended_cds)
                                            chr_loc_dict[transcript_name].append(extended_cds)
                                            forward_cds_phastcons_amount += float(phastcons_scores[extended_cds])
                                            #print(float(phastcons_scores[extended_cds]))

                                        leftover_distance = leftover_distance - previous_exon_distance
                                            
                            #print('Now UTR')  
                            if utr_end >= nuc_distance:
                                #print(transcript_name)
                                nucs_in_utr = int(transcript_end) + nuc_distance
                                #print(nucs_in_utr)
                                for utr_nucs in range((int(transcript_end)+1),(nucs_in_utr+1)):
                                    #print(utr_nucs)
                                    chr_loc_dict[transcript_name].append(utr_nucs)
                                    forward_utr_phastcons_amount += float(phastcons_scores[utr_nucs])
                                    #print(float(phastcons_scores[utr_nucs]))
                                    
                            elif utr_end < nuc_distance:
                                #print(transcript_name)
                                leftover_utr = exon_dict[(transcript_name,(current_exon+1))][1] - int(transcript_end)
                                leftover_utr = nuc_distance - leftover_utr
                                #next_utr = exon_dict[(transcript_name,(current_exon+2))][0] + leftover_utr
                                #print(leftover_utr)
                                #print(transcript_end)
                                if len(exon_list_end) > (current_exon+1):
                                    stop_codon_exon = current_exon + 2
                                    
                                    leftover_utr = exon_dict[(transcript_name,(current_exon + 1))][1] - int(transcript_end)
                                    leftover_utr = nuc_distance - leftover_utr
                                    for present_exon in range(int(transcript_end),(exon_dict[(transcript_name,(current_exon + 1))][1]+1)):
                                        #print(present_exon)
                                        chr_loc_dict[transcript_name].append(present_exon)
                                        forward_utr_phastcons_amount += float(phastcons_scores[present_exon])
                                        #print(float(phastcons_scores[present_exon]))

                                    for next_exon in range(stop_codon_exon, (len(exon_list_end)+1)): #Here we will go through the last of the exons until we have reached the nucleotide amount needed or until we run 
                                    #out of exons to keep going. 
                                        remaining_nucs = leftover_utr
                                        next_nucs_avail = exon_dict[(transcript_name,(next_exon))][1] - exon_dict[(transcript_name,(next_exon))][0]

                                        if next_nucs_avail >= leftover_utr:
                                            finished_utr = leftover_utr + exon_dict[(transcript_name,(next_exon))][0] + 1
                                            for end_utr in range(exon_dict[(transcript_name,(next_exon))][0],(finished_utr+1)):
                                                #print(end_utr)
                                                chr_loc_dict[transcript_name].append(end_utr)
                                                forward_utr_phastcons_amount += float(phastcons_scores[end_utr])
                                                #print(float(phastcons_scores[end_utr]))
                                                break
                                            break
                                        elif next_nucs_avail < leftover_utr:
                                            for end_utr in range(exon_dict[(transcript_name,(next_exon))][0],(exon_dict[(transcript_name,(next_exon))][1]+1)):
                                                #print(end_utr)
                                                chr_loc_dict[transcript_name].append(end_utr)
                                                remaining_nucs = remaining_nucs - next_nucs_avail 
                                                forward_utr_phastcons_amount += float(phastcons_scores[end_utr])
                                                #print(float(phastcons_scores[end_utr]))


                                        #print(transcript_name)
                                        #print(transcript_end)
                                        #print(utr_end)
                                        
                                        #print(utr_nuc) #Works
                                                                            
                                elif len(exon_list_end) == current_exon + 1:
                                    #Here we will need to add the zeros since the UTR is short.
                                    for only_avail in range((int(transcript_end)+1),(exon_dict[(transcript_name,(current_exon+1))][1]+1)):
                                        #print(only_avail)
                                        chr_loc_dict[transcript_name].append(only_avail)
                                        forward_utr_phastcons_amount += float(phastcons_scores[only_avail])
                                        #print(float(phastcons_scores[only_avail]))

                            forward_cds_phastcons_average = forward_cds_phastcons_amount/nuc_distance #will need to put these into an outfile to go into R.
                            forward_utr_phastcons_average = forward_utr_phastcons_amount/nuc_distance 

                            transcript_conservation_dict[transcript_name] = [float(forward_cds_phastcons_average),float(forward_utr_phastcons_average)]
                            #print(transcript_conservation_dict[transcript_name])


    '''pos_phastcon_utr_total = 0
            pos_utr_length = 0

            for pos_nuc_utr in range(transcript_stop_beg_utr,transcript_stop_end_utr):
                if pos_nuc_utr in chr_loc_dict.keys():
                    pos_phastcon_utr_total += float(chr_loc_dict[pos_nuc_utr])
                    pos_utr_length += 1

            pos_phastcon_cds_total = 0
            pos_cds_length = 0

            for pos_nuc_cds in range(transcript_stop_end_cds,transcript_stop_front_cds):
                if pos_nuc_cds in chr_loc_dict.keys():
                    pos_phastcon_cds_total += float(chr_loc_dict[pos_nuc_cds])
                    pos_cds_length += 1

            pos_utr_phastcon_average = pos_phastcon_utr_total/pos_utr_length
            pos_utr_phastcon_average = round(pos_utr_phastcon_average,3)

            pos_cds_phastcon_average = pos_phastcon_cds_total/pos_cds_length
            pos_cds_phastcon_average = round(pos_cds_phastcon_average,3)'''
    
    outfile.write('transcript')
    outfile.write('\t')
    outfile.write('cds conserved ave')
    outfile.write('\n')
    outfile.write('utr conserved ave')
    outfile.write('\n')
    
    for cons_score in transcript_conservation_dict.keys():
            outfile.write(str(cons_score))
            outfile.write('\t')
            outfile.write(str(round(transcript_conservation_dict[cons_score][0],3)))
            outfile.write('\t')
            outfile.write(str(round(transcript_conservation_dict[cons_score][1],3)))
            outfile.write('\n')
    
    outfile.close()
    #print(phastcons_scores[229418255])
    #print(exon_dict)


#########################################################################
phastcon_small = open('phastcon_small_section.txt','r')
phastcon_chr1 = open('phastcon_Scores/chr1.phastCons100way.wigFix','r')
phastcon_chr2 = open('phastcon_Scores/chr2.phastCons100way.wigFix','r')
phastcon_chr3 = open('phastcon_Scores/chr3.phastCons100way.wigFix','r')
phastcon_chr4 = open('phastcon_Scores/chr4.phastCons100way.wigFix','r')
phastcon_chr5 = open('phastcon_Scores/chr5.phastCons100way.wigFix','r')
phastcon_chr6 = open('phastcon_Scores/chr6.phastCons100way.wigFix','r')
phastcon_chr7 = open('phastcon_Scores/chr7.phastCons100way.wigFix','r')
phastcon_chr8 = open('phastcon_Scores/chr8.phastCons100way.wigFix','r')
phastcon_chr9 = open('phastcon_Scores/chr9.phastCons100way.wigFix','r')
phastcon_chr10 = open('phastcon_Scores/chr10.phastCons100way.wigFix','r')
phastcon_chr11 = open('phastcon_Scores/chr11.phastCons100way.wigFix','r')
phastcon_chr12 = open('phastcon_Scores/chr12.phastCons100way.wigFix','r')
phastcon_chr13 = open('phastcon_Scores/chr13.phastCons100way.wigFix','r')
phastcon_chr14 = open('phastcon_Scores/chr14.phastCons100way.wigFix','r')
phastcon_chr15 = open('phastcon_Scores/chr15.phastCons100way.wigFix','r')
phastcon_chr16 = open('phastcon_Scores/chr16.phastCons100way.wigFix','r')
phastcon_chr17 = open('phastcon_Scores/chr17.phastCons100way.wigFix','r')
phastcon_chr18 = open('phastcon_Scores/chr18.phastCons100way.wigFix','r')
phastcon_chr19 = open('phastcon_Scores/chr19.phastCons100way.wigFix','r')
phastcon_chr20 = open('phastcon_Scores/chr20.phastCons100way.wigFix','r')
phastcon_chr21 = open('phastcon_Scores/chr21.phastCons100way.wigFix','r')
phastcon_chr22 = open('phastcon_Scores/chr22.phastCons100way.wigFix','r')
phastcon_chrX = open('phastcon_Scores/chrX.phastCons100way.wigFix','r')
phastcon_chrY = open('phastcon_Scores/chrY.phastCons100way.wigFix','r')

ref_file = open('refGene_nm.txt','r')

transcript_file_bed = open('stop_mutation_gene_strand_dir_fixed.bed','r') #non_stop_gene_strand_dir_v2.bed #stop_mutation_gene_strand_dir_fixed.bed #'NM_001100_tester.bed
phastcon_output = open('stop_mutation_transcript_phastcon_averages_chrY_updated.txt','w') #Output file is here
phastcon_order = [phastcon_chr1,phastcon_chr2,phastcon_chr3,phastcon_chr4,phastcon_chr5,phastcon_chr6,phastcon_chr7,phastcon_chr8,phastcon_chr9,phastcon_chr10,phastcon_chr11,phastcon_chr12,
phastcon_chr13,phastcon_chr14,phastcon_chr15,phastcon_chr16,phastcon_chr17,phastcon_chr18,phastcon_chr19,phastcon_chr20,phastcon_chr21,phastcon_chr22,phastcon_chrX,phastcon_chrY]

phastcon_analyzer(phastcon_chrY,ref_file,transcript_file_bed,phastcon_output)

#Make sure when writing an outfile that you change three titles so that the files are all working on the same chromosome