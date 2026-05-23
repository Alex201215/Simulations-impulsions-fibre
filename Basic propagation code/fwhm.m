function [fwhm] = fwhm(array_dep,array_indp)
% Array dépendant : Puissance par exemple
% Array indépendant : Temps par exemple
% Alors la fonction calculerais le FWHM du spectre de puissance
% Et retourne un Delta t représentant FWHM 
arguments (Input)
    array_dep;
    array_indp;
end

arguments (Output)
    fwhm;
end

% Identifier half max et index du sommet
half_max = max(array_dep) / 2;
[~, idx_sommet] = max(array_dep);

% Séparer signal en 2 par rapport au max
signal_gauche = array_dep(1:idx_sommet);
signal_droite = array_dep(idx_sommet:end);

% Trouver l'index qui correspond au point du FWHM
[~, idx_gauche] = min(abs(fliplr(signal_gauche) - half_max));
idx_gauche = idx_sommet - idx_gauche + 1;  % reconvertir l'index

[~, idx_droite] = min(abs(signal_droite - half_max));
idx_droite = idx_droite + idx_sommet - 1;

% Identifier à quelle valeur de l'axe indp il s'agit
t_gauche = array_indp(idx_gauche);
t_droite = array_indp(idx_droite);

% Faire la différence entre les deux pour avoir le FWHM
fwhm = t_droite - t_gauche;

end