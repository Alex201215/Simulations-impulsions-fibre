%%%% Main script to simulate a nedymium mode-locked fiber laser%%%%%%%%%%
%                                                                         %
%   Author: Michel Olivier                                                %
%   Affiliation: COPL, Université Laval, Québec, Canada                   %
%                                                                         %
%   Date of creation: 2022-08-22                                          %
%   Date of last modification: 2022-08-22                                 %
%                                                                         %
%   Rem.: Main script to simulate a Nd MLFL. ML is based on nonlinear     %
%   polarization evolution. The laser gain is evaluated through rate      %
%   equation solved in the steady state and using the absorption/emission %
%   cross sections of Nd. The 808 nm CW pump absorption is taken          %
%   into account along the length of the gain fiber. The propagation      %   
%   equation could be in a linear or in a circular polarization basis,    %
%   as determined by the user.                                            %
%                                                                         %
%   Rem.: Make sure to define the Output file parameters correctly.       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all;
close all;

tic;

disp('Propagation of a signal in a passive optical fiber.');
disp('-------------------------------');

%%Output files parameters
    
%Directory and name of the simulation (where to save final data and movie)

directory = 'C:\Users\Alexa\Documents\Maitrise\Simulations\FiberPropagation\simresults\';  %Make sure to adjust the name of the directory before running the simulations.
simname = 'Test_';

%Parameters for creating a movie files for the signal evolution

fileout1 = strcat(directory,simname,'_propagation1.avi');
screen_size = get(0, 'ScreenSize');
aviobj_pol1 = 0; %No movie generated if aviobj_pol1 = 0
%aviobj_pol1 = VideoWriter(fileout1,'Uncompressed AVI');  %A movie is saved in fileout.
if(aviobj_pol1 ~= 0) open(aviobj_pol1); end
frameskip1 = 500;    %To avoid using too much memory for the movie, we skip a certain number of numerical steps between each saving.

%Do we generate a pcolor graph (if yes, set to 1)
evolgraph1 = 0;

fileout2 = strcat(directory,simname,'_propagation2.avi');
screen_size = get(0, 'ScreenSize');
aviobj_pol2 = 0; %No movie generated if aviobj_pol2 = 0
%aviobj_pol2 = VideoWriter(fileout2,'Uncompressed AVI');  %A movie is saved in fileout.
if(aviobj_pol2 ~= 0) open(aviobj_pol2); end
frameskip2 = 500;    %To avoid using too much memory for the movie, we skip a certain number of numerical steps between each saving.

%Do we generate a pcolor graph (if yes, set to 1)
evolgraph2 = 1;

%%Parameters of the simulation

%General physics constants

h = 6.626e-34;  %Planck
c = 3e8;        %Speed of light
n2 = 2.1e-20;   %Nonlinear index

%Fiber lengths free-space length

l_PF1 = 10.0;               %length of passive fiber (rem: 'PF' stands for 'passive fiber' everywhere in the script)
l_PF2 = 20.0;

%Temporal sampling

n_pts = 2^12;             %number of points in the temporal and frequency domains (ideally a power of 2 to facilitate FFTs)
    
%Vector declaration

t = zeros(1, n_pts);
f = zeros(1, n_pts);
f_ord = zeros(1, n_pts);
lambda = zeros(1, n_pts);
A_t_in = complex(t);
A_t_out = complex(t);

%Temporal range considered in simulation and spatial step size

range_t = 20e-12;
dz = 0.5e-3;

%Definitions of time, frequency and wavelenght arrays

dt=range_t/(n_pts-1);

for k=1:1:n_pts
    t(k)=(k-1)*dt-range_t/2;
end

f = frequency_array(dt,n_pts);
f_ord = ordonner_vect_reel(f,n_pts);
    
lambda0 = 1550e-9;   %Reference wavelength for simulation
f0 = 3e8/lambda0;   %Reference frequency (f = 0 in simulation corresponds to f0 in reality)
lambda=3e8./(f+f0);
lambda_ord = ordonner_vect_reel(lambda,n_pts);      %To produce nice graphs, we need to reorder the data vectors.

%%Parameters of the fibers

%Raman transfer function

f_R = 0*0.18;          %Set to zero to ignore Raman scattering. If not, f_R = 0.18 in silica glass fiber.
h_R = Silica_Raman_transfer_funct(f, n_pts);        %This is the Hollenbeck representation of the silica Raman function

%Passive fiber 1 (Identical to gain fiber in our case)
    
beta1_PF1 = 0.0;                     %When beta1 = 0, we assume we are in the rest frame of a pulse at f0.
beta2_PF1 = 2.2e-26;                 %Value of beta2 at f0 [s^2/m]
beta3_PF1 = 0.0;                     %Value of beta3 at f0 [s^3/m]
beta_PF1 = 1/factorial(2)*beta2_PF1*(2*pi*f).^2+1/factorial(3)*beta3_PF1*(2*pi*f).^3;  %Propagation constant computed up to 3rd order

gamma_PF1 = 0*1.8e-3; %[1/(m*W)] @f0

%Passive fiber 1 (Identical to gain fiber in our case)
    
beta1_PF2 = 0.0;                     %When beta1 = 0, we assume we are in the rest frame of a pulse at f0.
beta2_PF2 = -2.2e-26;                 %Value of beta2 at f0 [s^2/m]
beta3_PF2 = 0.0;                     %Value of beta3 at f0 [s^3/m]
beta_PF2 = 1/factorial(2)*beta2_PF2*(2*pi*f).^2+1/factorial(3)*beta3_PF2*(2*pi*f).^3;  %Propagation constant computed up to 3rd order

gamma_PF2 = 0*1.8e-3; %[1/(m*W)] @f0
      
%Number of steps to consider during propagation in each fiber

n_steps_PF1 = l_PF1/dz;
n_steps_PF2 = l_PF2/dz;

%%Input signal

amp = sqrt(1*10000);  %Amplitude of the seed pulse
width = 100e-15;    %FWHM of the seed pulse
chirp = 0.0;        %Chirp of the seed pulse
center_freq = 3e8/1550e-9-f0;  %We optimize the seed wavelength to get good reflection at filter 2.
freq_shift = 3e8/1550e-9-f0;

%A_t_in_x = amp*sech(1.76*t/width);
A_t_in_x = exp(-i*2*pi*center_freq*t).*complex_gaussian(n_pts,t,amp,0.0, width,chirp);  %Definition of the x-polarized seed pulse as a gaussian pulse

%A_t_in_y = 0*exp(-1i*pi/2)*amp*sech(1.76*t/width);
A_t_in_y = 0*complex_gaussian(n_pts,t,amp,0.0, width,chirp);  %Definition of the y-polarized seed pulse as a gaussian pulse or zero

A_f_in_x = ifft(A_t_in_x,n_pts);
A_f_in_y = ifft(A_t_in_y,n_pts);

A_t_input = A_t_in_x;
A_f_input = A_f_in_x;

figure();
subplot(2,1,1);
plot(t/1e-12,abs(A_t_in_x).^2,'r',t/1e-12,abs(A_t_in_y).^2,'b','Linewidth',2);
xlabel('t [ps]');
ylabel('P [W]');
title('Input signal');
legend('x-pol','y-pol');
subplot(2,1,2);
plot(f/1e12,abs(A_f_in_x).^2,'r',f/1e12,abs(A_f_in_y).^2,'b','Linewidth',2);
xlabel('f-f_0 [THz]');
ylabel('S [W]');
title('Input spectrum');
legend('x-pol','y-pol');

% 
% savefig(strcat(directory,simname,'input.fig'));
% 
% disp('Input signal graph saved in selected directory.');
% disp('Press any key to continue.');
% pause();

%%Estimation of dispersion and nonlinear lengths

%disp('Estimation of the dispersion and nonlinear lenghts.');
%T0 = width/1.76;
%P0 = amp^2;

%L_D = T0^2/abs(beta2_PF)
%L_NL = 1/(gamma_PF*P0)
%N = sqrt(L_D/L_NL)
% disp('Press any key.');
% pause();
  
%%Propagation of the signal

%Fiber 1
disp('Fiber 1');

[A_t_out1_x, A_t_out1_y, fwhm_x1, fwhm_y1] = prop_fiber_pol_lin(t, f, n_pts, l_PF1, n_steps_PF1, A_t_in_x, A_t_in_y, beta_PF1, gamma_PF1, f_R, h_R, 0, 0, aviobj_pol1, frameskip1,evolgraph1);

A_f_out1_x = ifft(A_t_out1_x,n_pts);
A_f_out1_y = ifft(A_t_out1_y,n_pts);

disp('Fiber 2');

[A_t_out2_x, A_t_out2_y, fwhm_x2, fwhm_y2] = prop_fiber_pol_lin(t, f, n_pts, l_PF2, n_steps_PF2, A_t_out1_x, A_t_out1_y, beta_PF2, gamma_PF2, f_R, h_R, 0, 0, aviobj_pol2, frameskip2,evolgraph2);

A_f_out2_x = ifft(A_t_out2_x,n_pts);
A_f_out2_y = ifft(A_t_out2_y,n_pts);

disp('Propagation complete.');
% disp('Press any key to continue.');
% pause();

%%Output signal

% figure();
% subplot(2,1,1);
% plot(t/1e-12,abs(A_t_out_x).^2,'r',t/1e-12,abs(A_t_out_y).^2,'b','Linewidth',2);
% xlabel('t [ps]');
% ylabel('P [W]');
% title('Output signal');
% legend('x-pol','y-pol');
% subplot(2,1,2);
% plot(f/1e12,abs(A_f_out_x).^2,'r',f/1e12,abs(A_f_out_y).^2,'b','Linewidth',2);
% xlabel('f-f_0 [THz]');
% ylabel('S [W]');
% title('Output spectrum');
% legend('x-pol','y-pol');
% 
% savefig(strcat(directory,simname,'output.fig'));
% 
% disp('Output signal graph saved in selected directory.');

figure();
subplot(2,1,1);
plot(t/1e-12,abs(A_t_input).^2,'r',t/1e-12,abs(A_t_out1_x).^2,'b','Linewidth',2);
xlabel('t [ps]');
ylabel('P [W]');
title('Input-Output signals');
legend('Input','Output');
subplot(2,1,2);
semilogy(f_ord/1e12,ordonner_vect_reel(abs(A_f_input).^2,n_pts),'r',f_ord/1e12,ordonner_vect_reel(abs(A_f_out1_x).^2,n_pts),'b','Linewidth',2);
xlabel('f-f_0 [THz]');
ylabel('S [W]');
title('Input-Output spectra');
%legend('Input','Output');
%legend('x-pol','y-pol');

savefig(strcat(directory,simname,'input_output.fig'));

disp('Input-Output signal graph saved in selected directory.');
% disp('Press any key to continue.');
% pause();

%% Graph pour la durée pleine largeur à mi-hauteur de l'impulsion selon z
zarray = linspace(0, l_PF2, length(fwhm_x2));

% Calcul analytique d'Agrawal
T_fwhm_initial = width;
L_D = (T_fwhm_initial^2)/((4*log(2))*abs(beta2_PF2));
fwhm_analytique_agrawal = T_fwhm_initial*sqrt(1 + ((zarray-10)./L_D).^2);

% Affichage des FWHM théorique et numériques
figure();
%plot(zarray, fwhm_x2/1e-12, 'r', zarray, fwhm_y2/1e-12, 'b', zarray, fwhm_analytique_agrawal/1e-12, 'g', 'Linewidth',2);
plot(zarray, fwhm_x2/1e-12, 'r', zarray, fwhm_y2/1e-12, 'b', 'Linewidth',2);
legend('FWHM-x', 'FWHM-y', 'FWHM théorique');
xlabel('z [m]');
ylabel('FWHM [fs]');
title('FWHM temporel en propagation');

%%Closing the avi
     
if(aviobj_pol1 ~= 0) close(aviobj_pol1); end
if(aviobj_pol2 ~= 0) close(aviobj_pol2); end

toc;
