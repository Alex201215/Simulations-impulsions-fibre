function f_inst = inst_freq(t,a,n_pts)

%%Michel Olivier (COPL, Université Laval, Québec, Canada)
%%Dernière modification: 11/05/2016

%%input: 
%   t: vecteur temps (float)
%   a: signal temporel (complex float)
%   n_pts: nombre de points (integer)
%   

%Output:
%   f_inst = vecteur fréquence instantanée (float)


%Definition de la fonction
    
    delta_t = abs(t(2)-t(1));

    for k = 1:n_pts,
		phase_wrap(k) = angle(a(k));
    end

    phase = unwrap(phase_wrap);
    
	for k = 2: n_pts-1,
		dphase(k)=phase(k-1)-phase(k+1);
        f_inst(k) = dphase(k)/(2.0*delta_t)/(2.0*pi);
    end

    %dphase(1) = (2.0*dphase(2)-dphase(3))/(2.0*pi);
	%dphase(n_pts) = (2.0*dphase(n_pts-1)-dphase(n_pts-2))/(2.0*pi);
    
	f_inst(1) = (2.0*f_inst(2)-f_inst(3));
	f_inst(n_pts) = (2.0*f_inst(n_pts-1)-f_inst(n_pts-2));

    %output = f_inst;

