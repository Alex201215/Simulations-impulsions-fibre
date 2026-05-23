function y = complex_gaussian(n_pts,x,amp,centre, FWHM,chirp_param)

%%Fonction pour générer une impulsion gaussienne chirpée

%%Michel Olivier (COPL, Université Laval, Québec, Canada)
%Dernière modification: 11/05/2016

%%Input: 
%   n_pts: nombre de données dans les vecteurs (integer)
%   x: vecteur variable indépendante (float)
%   amp: amplitude crête de la gaussienne (float)
%   centre: centre de la gaussienne sur l'axe des x (float)
%   FWHM: largeur à mi-hauteur de la gaussienne en puissance (float)
%   chirp_param: paramètre de chirp (float)
 

%%Output:
%   y: vecteur de n_pts valeurs correspondant au signal y de forme
%gaussienne généré(complex float).

y = amp*exp(-2*log(2)*(1+sqrt(-1)*chirp_param)*((x-centre)./FWHM).^2);
