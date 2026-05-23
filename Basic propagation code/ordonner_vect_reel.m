function [vect_ord] = ordonner_vect_reel(vect_des, n_pts)
%
%ordonner_vect_reel
%
%Copyright: Michel Olivier (COPL, Université Laval, Québec, Canada)
%Last modified: 10/02/2011
%
%Fonction pour remettre en ordre croissant le vecteur fréquence utilisé par
%Matlab lors des FFT. Ceci permet de faire de plus beaux graphiques lorsque
%nous relions les points.
%
%

%Paramètres en input:

     %vect_des : vecteur à remettre en ordre (float)
     %n_pts: nombre de points au niveau temporel (int)
     
          
%Paramètres en output:

     %vect_ord: vecteur ordonné (float)
        
     
%Routine

for n = 1:n_pts
    
    if(n<n_pts/2),vect_ord(n)=vect_des(n+n_pts/2+1);,end
    if(n>=n_pts/2),vect_ord(n)=vect_des(n-n_pts/2+1);,end
    
end



