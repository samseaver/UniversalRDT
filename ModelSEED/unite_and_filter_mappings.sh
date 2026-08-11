#!/bin/sh
# unite the mappings of all reactions in one file, with each line
# holding the mapping for one atom pair of one reaction, format: rxnxxxxx atom1=atom2
mkdir -p results
echo -n "" > results/all_mapping.txt
for rxn in $(ls -1 reaction_intermediates | sort)
do
rxn_folder=reaction_intermediates/$rxn
sed 's/,/\n/g' $rxn_folder/mapping.txt | sort > $rxn_folder/mapping.sorted.txt
cat $rxn_folder/mapping.sorted.txt | sed "s/^/$rxn /"  >> results/all_mapping.txt
done
# failsafe: if this errouneous pattern occurs, just remove it
sed -i 's/to_species://g; s/from_species://g' results/all_mapping.txt

# Row-level filter over all_mapping.txt.
#
# RDT sometimes emits rows that don't match the single-pair canonical form:
#   - run-on chains  cpd:C#6=cpd:O#1=cpd:O#2=cpd:O#1  (when RDT can't pick
#                    a single 1-1 target for a symmetric group, e.g. the
#                    two O of CO2 in a decarboxylation)
#   - dangling orphans  cpd:C#1  (atom with no partner)
#   - two-letter element symbols  cpd:Cl#1, cpd:Fe#2, cpd:Mg#1, ...
#     that the fixed-width regex ".#" cannot match
#   - cross-element pairs  cpd:O#1=cpd:S#2 (near-isomorphic subgraphs
#     fooling the alignment)
#
# The previous filter rejected the *entire* reaction on any single bad
# row (including all its valid rows). This filter drops only the bad
# rows and preserves the reaction's valid pairs, enforcing the
# element-pair constraint by construction so no separate whitelist
# stage is needed.
#
# For each raw row, split its body at "=", keep every adjacent pair
# whose endpoints are canonical atom references (widened element slot
# to 1-2 chars) and share the same element. Dedup per (rxn, pair)
# collapses RDT's symmetric duplicates.
awk '
BEGIN { PAIR = "^cpd[0-9]{5}:[A-Za-z]{1,2}#[0-9]+$" }
{
    rxn = $1
    n = split($2, p, "=")
    for (i = 1; i < n; i++) {
        a = p[i]; b = p[i+1]
        if (a !~ PAIR || b !~ PAIR) continue
        match(a, /:[A-Za-z]{1,2}#/); ea = substr(a, RSTART+1, RLENGTH-2)
        match(b, /:[A-Za-z]{1,2}#/); eb = substr(b, RSTART+1, RLENGTH-2)
        if (ea != eb) continue
        line = rxn " " a "=" b
        if (!(line in seen)) { seen[line] = 1; print line }
    }
}' results/all_mapping.txt | sort > results/all_mapping_no_problem.txt
cut -d' ' -f1 results/all_mapping_no_problem.txt | sort -u > results/rxns_no_problems.txt

# The pre-awk filter produced these intermediate files; kept as
# empty stubs during migration so downstream tooling doesn't error
# on missing files. Delete on next release.
: > results/problem_mappings.txt
: > results/problem_rxns_with_mappings.txt
: > results/all_mapping_few_problem.txt
: > results/problem_atom_pairs.txt
: > results/problem_rxns_with_pair_issues.txt

# some other derivatives
sort results/all_mapping_no_problem.txt > results/all_mapping.sorted.txt
grep ':N#' results/all_mapping.sorted.txt > results/all_mapping.N.sorted.txt
sed 's/ .*//' results/all_mapping.N.sorted.txt | sort | uniq -c | sort -n > results/all_rxn_N_count.txt
sed 's/ *//; s/ .*//' results/all_rxn_N_count.txt | sort -n | uniq -c > results/all_rxn_N_count.histo

sed 's/.* //; s/=/\n/' results/all_mapping.N.sorted.txt | sort -u > results/all_atoms.N.sorted.txt
# in how many mappings / reactions occur certain species (atoms)?
sed 's/.* //; s/=/\n/' results/all_mapping.N.sorted.txt | sort | uniq -c | sort -n > results/all_atoms.N.count.txt
# histogram, how many atoms occur in how many mappins/reactions
sed 's/ *//; s/ .*//' results/all_atoms.N.count.txt | sort -n | uniq -c > results/all_atoms.N.count.histo
