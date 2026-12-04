load C:\Users\germa\OneDrive\Prácticas_MatLAB\Bioinformática_&_Biofísica estructural\Python_Bioingeniería y Biofísica Estructural\pdb1mbo.ent, mioglobina
hide everything
remove resn HOH
show cartoon, mioglobina
color slate, mioglobina
select grupo_hemo, resn HEM
show sticks, grupo_hemo
color firebrick, grupo_hemo
select his_proximal, resi 93 and name CB+CG+ND1+CD2+CE1+NE2
show sticks, his_proximal
color yellow, his_proximal
zoom grupo_hemo, 10
