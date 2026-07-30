#!/bin/sh
# unite the mappings of all reactions in one file, with each line
# holding the mapping for one atom pair of one reaction, format: rxnxxxxx atom1=atom2 
echo -n "" > all_mapping.txt
for rxn in $(ls -1 reaction_intermediates | sort)
do
rxn_folder=reaction_intermediates/$rxn
sed 's/,/\n/g' $rxn_folder/mapping.txt | sort > $rxn_folder/mapping.sorted.txt
cat $rxn_folder/mapping.sorted.txt | sed "s/^/$rxn /"  >> all_mapping.txt
done

# this file may contain errors, filter them out
grep -v 'rxn..... cpd.....:.#[0-9]*=cpd.....:.#[0-9]*$' all_mapping.txt > problem_mappings.txt
cat problem_mappings.txt | cut -f1 -d" " | sort -u > problem_rxns_with_mappings.txt
grep -v -f problem_rxns_with_mappings.txt all_mapping.txt > all_mapping_few_problem.txt

# now there still can exist mappings between atoms of different elements, filter them
cat all_mapping_few_problem.txt | sed 's/[^:]*://; s/#.*://; s/#.*//' | sort -u | grep -v -f correct_atom_pairs.txt | sed 's/^\(.\)/\1.*/' > problem_atom_pairs.txt
grep -f problem_atom_pairs.txt all_mapping_few_problem.txt | cut -f1 -d" " | sort -u > problem_rxns_with_pair_issues.txt 
grep -v -f problem_rxns_with_pair_issues.txt all_mapping_few_problem.txt > all_mapping_no_problem.txt
cut -d' ' -f1 all_mapping_no_problem.txt | sort -u > rxns_no_problems.txt

#cat all_mapping_no_problem.txt | cut -f1 -d" " | sort -u | wc -l

# some other derivatives
sort all_mapping_no_problem.txt > all_mapping.sorted.txt
grep ':N#' all_mapping.sorted.txt > all_mapping.N.sorted.txt
sed 's/ .*//' all_mapping.N.sorted.txt | sort | uniq -c | sort -n > all_rxn_N_count.txt
sed 's/ *//; s/ .*//' all_rxn_N_count.txt | sort -n | uniq -c > all_rxn_N_count.histo

sed 's/.* //; s/=/\n/' all_mapping.N.sorted.txt | sort -u > all_atoms.N.sorted.txt
# in how many mappings / reactions occur certain species (atoms)?
sed 's/.* //; s/=/\n/' all_mapping.N.sorted.txt | sort | uniq -c | sort -n > all_atoms.N.count.txt
# histogram, how many atoms occur in how many mappins/reactions
sed 's/ *//; s/ .*//' all_atoms.N.count.txt | sort -n | uniq -c > all_atoms.N.count.histo
