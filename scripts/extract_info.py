import pandas as pd

stop_loss_names = pd.read_csv('clinvar_result_stop_lost.txt',sep='\t')

full_names = stop_loss_names[stop_loss_names.columns[0]]

#print(full_names[0])

#Here we're going to extract NM_ from the whole entire name they have given, it's too much info. 
list_of_genes_loss = []
for position in full_names:
   gene_name = ''
   for gaining in range(len(position)):
     if position[0] == 'N':
       if position[gaining] != '.':
         gene_name = gene_name + position[gaining]
       elif position[gaining] == '.':
         break
     else:
       pass
     
   if 'N' in gene_name:
     list_of_genes_loss.append(gene_name)
    
   
   
#print(len(list_of_genes_loss)) 
#Works perfectly. Don't touch it.  

gene_list_outfile = open('stop_loss_gene_list.txt','w')

for loss in list_of_genes_loss:
   gene_list_outfile.write(str(loss))
   gene_list_outfile.write('\t')
   gene_list_outfile.write('\n')

gene_list_outfile.close()
