function [vect_ord] = ordonner_vect_complexe(vect_des, n_pts)
%
%ordonner_vect_complexe
%
%Copyright: Michel Olivier (COPL, Université Laval, Québec, Canada)
%Last modified: 10/02/2011
%
%Fonction pour remettre en ordre croissant de fréquence un vecteur complexe 
%obtenu par une FFT dans Matlab. Ceci permet de faire de plus beaux graphiques lorsque
%nous relions les points.
%
%

%Paramètres en input:

     %vect_des : vecteur à remettre en ordre (complex float)
     %n_pts: nombre de points au niveau temporel (int)
     
          
%Paramètres en output:

     %vect_ord: vecteur ordonné (complexe float)
        
     
%Routine

for n = 1:n_pts
    
    if(n<n_pts/2),vect_ord(n)=vect_des(n+n_pts/2+1);,end
    if(n>=n_pts/2),vect_ord(n)=vect_des(n-n_pts/2+1);,end
    
end



