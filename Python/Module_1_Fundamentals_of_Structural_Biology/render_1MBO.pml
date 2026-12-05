load "D:/Bioengineering_And_Programming_Projects/Python_Bioinformatics_And_Structural_Biophysics/Python/Module_1_Fundamentals_of_Structural_Biology/pdb1mbo.ent",mioglobina
hide everything
remove resn HOH
show cartoon,mioglobina
color slate,mioglobina
select grupo_hemo,resn HEM
show sticks, grupo_hemo
color firebrick, grupo_hemo
select his_proximal, resi 93 and name CB+CG+ND1+CD2+CE1+NE2
show sticks, his_proximal
color yellow, his_proximal
zoom grupo_hemo,10
