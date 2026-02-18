option solver snopt; 
param R1; #number of voxels of PTV_68
param R2; #number of voxels of Rectum
param R3; #number of voxels of Bladder
param bmlt; 	#number of beamlets 
param D_PTV_68{1 .. R1, 1 .. bmlt} default 0;
param D_Rectum{1 .. R2, 1 .. bmlt} default 0;
param D_Bladder{1 .. R3, 1 .. bmlt} default 0;
param UB1;
param UB2;
param UB3;
param t;
param epsilon;
param OAR_targetUB;
var x {1 .. bmlt} >= 0, default 1; 
var gEUD_PTV_68OAR >=0, default 0;
var gEUD_PTV_68 >=0, default 0;
var gEUD_Rectum >=0, default 0;
var gEUD_Bladder >=0, default 0;
param a{1 .. 4}; 
param v{1 .. 4}; 
param w{1 .. 4}; 
param EUD0{1 .. 4}; 
minimize Total_Cost: - log((1+(gEUD_Rectum/EUD0[2])^v[2])^-1)- log((1+(gEUD_Bladder/EUD0[3])^v[3])^-1);
 s.t. 
equalityTarget: 	 gEUD_PTV_68>= t; 
constraintOAR_Target: gEUD_PTV_68OAR <= OAR_targetUB;
geudPTV_68: 	((1/R1)*(sum {i in 1..R1} (sum {j in 1..bmlt} x[j]*D_PTV_68[i,j])^a[1]))^(1/a[1]) = gEUD_PTV_68; 
geudPTV_68OAR: 	((1/R1)*(sum {i in 1..R1} (sum {j in 1..bmlt} x[j]*D_PTV_68[i,j])^a[4]))^(1/a[4]) = gEUD_PTV_68OAR;
#OAR_UB2: 	((1/R2)*(sum {i in 1..R2} (sum {j in 1..bmlt} x[j]*D_Rectum[i,j])^a[2]))^(1/a[2]) <= UB2; 
geudRectum: 	((1/R2)*(sum {i in 1..R2} (sum {j in 1..bmlt} x[j]*D_Rectum[i,j])^a[2]))^(1/a[2]) = gEUD_Rectum; 
#OAR_UB3: 	((1/R3)*(sum {i in 1..R3} (sum {j in 1..bmlt} x[j]*D_Bladder[i,j])^a[3]))^(1/a[3]) <= UB3; 
geudBladder: 	((1/R3)*(sum {i in 1..R3} (sum {j in 1..bmlt} x[j]*D_Bladder[i,j])^a[3]))^(1/a[3]) = gEUD_Bladder; 
