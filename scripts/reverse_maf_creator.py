import pandas as pd

def ref_sequence(input_file,info_csv,dict):
    info_file = pd.read_csv(input_file,sep='\t',header=None)

    info_file.to_csv(info_csv,index=False)
    species_info = pd.read_csv(info_csv,sep='\t',header=None,skiprows=1)

    #species_info.loc[len(species_info.index)] = ['a score']
    #species_info.join(species_info.str.split(' ',expand=True))

    pd.set_option('display.max_colwidth', None) #this is to make sure you get the full sequence, otherwise it does get cutoff.



    #print(species_info.iloc[1,:])
    #tester = str(species_info.loc[1])
    #tester = tester.split(' ')
    #seq_tester = tester[10]
    #seq_tester = seq_tester.split('\n')
    #seq_tester = str(seq_tester[0])

    #for tn in seq_tester:
        #print(tn)
    #print(seq_tester) #Currently works with a length of 14 columns, but you'll need to use column #10

    for rn in range(1,len(species_info)):
        gene_info = str(species_info.loc[rn]) #change this to species_info.loc[rn]
        gene_info = gene_info.split()
        #gene_info.remove('')

        #print(gene_info)

        
        seq_area = str(gene_info[7])
        
        complimentary_seq = ''

        for nuc in seq_area:
            if nuc == 'A':
                complimentary_seq += 'T'
                
            elif nuc == 'T':
                complimentary_seq += 'A'

            elif nuc == 'G':
                complimentary_seq += 'C'

            elif nuc == 'C':
                complimentary_seq += 'G'

            else:
                complimentary_seq += '-'

        access_name = str(gene_info[2])

        dir_strand = str(gene_info[5])
        compliment_dir = ''
        if dir_strand == "+":
            compliment_dir += '-'

        elif dir_strand == '-':
            compliment_dir += '+'

        dict[access_name] = (str(gene_info[0]), str(gene_info[1]), str(gene_info[3]),str(gene_info[4]),str(compliment_dir),str(gene_info[6]),complimentary_seq)   
                


##########################################

anti_sense_file = open('NM_001267035.maf','r')
converterd_csv_file = 'NM_001267035_csv.txt'

sense_output = open('NM_001267035_sense.txt','w')

complimentary_dict = {}

ref_sequence(anti_sense_file,converterd_csv_file,complimentary_dict)

sense_output.write('a')
sense_output.write(' ')
sense_output.write('score=0.000000')

sense_output.write('\n')


for comp_key in complimentary_dict.keys():
    
    sense_output.write(str(complimentary_dict[comp_key][1]))
    sense_output.write(' ')
    sense_output.write(str(comp_key))
    sense_output.write('\t')
    sense_output.write(str(complimentary_dict[comp_key][2]))
    sense_output.write(' ')
    sense_output.write(str(complimentary_dict[comp_key][3]))
    sense_output.write(' ')
    sense_output.write(str(complimentary_dict[comp_key][4]))
    sense_output.write(' ')
    sense_output.write(str(complimentary_dict[comp_key][5]))
    sense_output.write(' ')
    sense_output.write(str(complimentary_dict[comp_key][6]))
    sense_output.write('\n')
    

sense_output.close()