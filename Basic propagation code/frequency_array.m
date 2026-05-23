function output = frequency_array(delta_t,n_pts)
%
%frequency_array(delta_t,n_pts)
%
%Copyright: Michel Olivier (COPL, Université Laval, Québec, Canada)
%Last modified: 25/01/2008
%
%This function generates a frequency array related to the time array
%previously defined.
%
%Output:
%   Array of n_pts values of frequency (float)
%Parameters: 
%   delta_t: time sample (float)
%   n_pts: number of points in the array (integer)
%

%Definition of the function

    for k = 1:n_pts/2+1,
        f(k) = (k-1)/(delta_t*n_pts);
    end
	
    for k = n_pts/2+2:n_pts,
        f(k) = -(1/(2*delta_t)-(k-n_pts/2-1)/(delta_t*n_pts));
    end

    output = f;