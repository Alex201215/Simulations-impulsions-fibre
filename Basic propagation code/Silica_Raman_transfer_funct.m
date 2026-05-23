%%%% Function to generate the Raman transfer function in silica %%%%%%%%%%%
%                                                                         %
%   Author: Michel Olivier                                                %
%   Affiliation: COPL, Université Laval, Québec, Canada                   %
%                                                                         %
%   Date of creation: 2016-09-21                                          %
%   Date of last modification: 2017-11-21                                 %
%                                                                         %
%   Rem.:This function computes the Raman response of silica.             %
%   It is based on Hollenbeck, D and Cantrell, C. D.,                     %
%   "Multiple-vibrationnal-mode model for fiber-optic Raman gain          % 
%   spectrum and response function," J.opt. Soc. AM. B, 19(12),           %
%   pp. 2886-2892, Dec. 2002.                                             %
%                                                                         %
%   Output:                                                               %
%   Raman: Raman transfer function normalized such that its integral      %
%   over time gives one (complex)                                         %
%                                                                         %
%   Input:                                                                %
%   f: frequency array (float)                                            %
%   n_pts: number of points in the array (integer)                        %
%                                                                         %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Raman = Silica_Raman_transfer_funct(f, npts)

%Data from article

c=3.0e10;

k(1)=56.25;
k(2)=100.00;
k(3)=231.25;
k(4)=362.50;
k(5)=463.00;
k(6)=497.00;
k(7)=611.50;
k(8)=691.67;
k(9)=793.67;
k(10)=835.50;
k(11)=930.00;
k(12)=1080.00;
k(13)=1215.00;

A(1)=1.00;
A(2)=11.40;
A(3)=36.67;
A(4)=67.67;
A(5)=74.00;
A(6)=4.50;
A(7)=6.80;
A(8)=4.60;
A(9)=4.20;
A(10)=4.50;
A(11)=2.70;
A(12)=3.10;
A(13)=3.00;

gausswidth(1)=52.10;
gausswidth(2)=110.42;
gausswidth(3)=175.00;
gausswidth(4)=162.50;
gausswidth(5)=135.33;
gausswidth(6)=24.50;
gausswidth(7)=41.50;
gausswidth(8)=155.00;
gausswidth(9)=59.50;
gausswidth(10)=64.30;
gausswidth(11)=150.00;
gausswidth(12)=91.00;
gausswidth(13)=160.00;

lorentzwidth(1)=17.37;
lorentzwidth(2)=38.81;
lorentzwidth(3)=58.33;
lorentzwidth(4)=54.17;
lorentzwidth(5)=45.11;
lorentzwidth(6)=8.17;
lorentzwidth(7)=13.83;
lorentzwidth(8)=51.67;
lorentzwidth(9)=19.83;
lorentzwidth(10)=21.43;
lorentzwidth(11)=50.00;
lorentzwidth(12)=30.33;
lorentzwidth(13)=53.33;

%Parameters computed from data

for m=1:13
    omega_0(m)=2*pi*c*k(m);
    Gamma(m)=pi*c*gausswidth(m);
    gamma(m)=pi*c*lorentzwidth(m);
end


%Frequency vector

f_min = min(f);
f_max = max(f);

f_range = f_max-f_min;

%Time vector

dt = (npts-1)/(npts*f_range);

tmin = 0;


for n=1:npts
    t(n)=tmin+(n-1)*dt;
end

tmax = max(t);

%Raman response htot(t)

htot = zeros(size(t));

for n=1:npts
    for m=1:13
        if(t(n)==0)h(n,m)=0;
        else h(n,m)=A(m)*exp(-gamma(m)*t(n))*exp(-0.25*(Gamma(m)*t(n))^2)*sin(omega_0(m)*t(n))*heaviside(t(n));
        end
        htot(n)=htot(n)+h(n,m);
    end
end

%Normalization of htot(t)

inth=0.0;

for n=2:npts
    inth= inth+dt*htot(n-1);
end

htot = htot/inth;

%Raman transfer function h(omega)

Raman = tmax*ifft(htot);

