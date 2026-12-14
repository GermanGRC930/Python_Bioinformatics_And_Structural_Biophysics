load "D:\Bioengineering_And_Programming_Projects\Python_Bioinformatics_And_Structural_Biophysics\Python\..\Data\ENT\pdb1ubq.ent", Ubiquitina
hide everything
remove resn HOH
show cartoon,Ubiquitina
color slate, Ubiquitina
select n_terminal, resi 1 and name CA
show spheres, n_terminal
color green, n_terminal
select c_terminal, resi 76 and name CA
show spheres, c_terminal
color red, c_terminal
