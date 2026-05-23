%prop_fiber_pol_lin
%Michel Olivier
%14/02/2021

%Function to propagate signal in a fiber, taking into account polarization effects.
%It includes losses, dispersion up to beta_8, and Kerr and Raman nonlinear effects.
%It computes the evolution based on linear polarization components.

%%Input:
%t: time array
%f: frequency array
%n_pts: number of points in time (length of each array)
%L: fiber length
%n_steps: number of spatial steps
%A_t_in_x (or y): complex array representing input signal in x (or y) polarization
%beta: real array representing dispersion function beta(f)
%gamma0: value of Kerr parameter at central wavelength
%f_R: Raman fraction for the fiber material
%h_R: Raman transfer function for the fiber material (complex vector)
%delta_beta_0: phase velocity difference between x and y polarizations
%delta_beta_1: birefringence (group velocity difference between x and y polarizations
%aviobj: name of stream to save movie (0 means no movie)
%skip: number of spatial steps to skip between each movie frame
%evolgraph: set to 1 to generate a pcolor graph of the evolution

%%Output:
%A_t_out_x (or y): complex array representing output signal in x (or y) polarization

function [A_t_out_x, A_t_out_y, fwhm_x, fwhm_y] = prop_fiber_pol_lin(t, f, n_pts, L, n_steps, A_t_in_x, A_t_in_y, beta, gamma0, f_R, h_R, delta_beta_0, delta_beta_1, aviobj, skip, evolgraph);

%Preliminaries

c = 3e8;

delta_z = L/n_steps;
    
delta_t = t(2)-t(1);
range_t = max(t)-min(t);
    
%Declaring and initializing arrays

fwhm_x = zeros(1, n_pts-1);
fwhm_y = zeros(1, n_pts-1);
    
D_f_x = complex(t);
D_f_y = complex(t);

A_t_out_x = complex(t);
A_t_out_y = complex(t);

A_f_out_x = complex(t);
A_f_out_y = complex(t);

K1_x = complex(t);
K2_x = complex(t);
K3_x = complex(t);
K4_x = complex(t);

K1_y = complex(t);
K2_y = complex(t);
K3_y = complex(t);
K4_y = complex(t);
    
A_t_out_x = A_t_in_x;
A_t_out_y = A_t_in_y;
   
%Definition of the dispersion operator
    
D_f_x = exp(i*beta*delta_z);
D_f_y = exp(i*beta*delta_z+i*delta_beta_1*(2*pi*f)*delta_z);
       
%%Dispersion only for 1st half step

A_f_out_x = ifft(A_t_out_x);
A_f_out_y = ifft(A_t_out_y);
A_f_out_x = sqrt(D_f_x).*A_f_out_x;
A_f_out_y = sqrt(D_f_y).*A_f_out_y;
A_t_out_x = fft(A_f_out_x);
A_t_out_y = fft(A_f_out_y);

%%Intermediate steps: dispersion and nonlinearity
    
l = 1;

for m = 1:n_steps-1,
    
    z = delta_z/2+(m-1)*delta_z;
    
    %%Nonlinearity
    
    [K1_x K1_y] = Nonlinear_F_pol(t, z, A_t_out_x, A_t_out_y, n_pts, delta_beta_0, gamma0, f_R, h_R);
    [K2_x K2_y] = Nonlinear_F_pol(t, z+0.5*delta_z, A_t_out_x+0.5.*K1_x.*delta_z, A_t_out_y+0.5.*K1_y.*delta_z, n_pts, delta_beta_0, gamma0, f_R, h_R);
    [K3_x K3_y] = Nonlinear_F_pol(t, z+0.5*delta_z, A_t_out_x+0.5.*K2_x.*delta_z, A_t_out_y+0.5.*K2_y.*delta_z, n_pts, delta_beta_0, gamma0, f_R, h_R);
    [K4_x K4_y] = Nonlinear_F_pol(t, z+delta_z, A_t_out_x+K3_x.*delta_z, A_t_out_y+K3_y.*delta_z, n_pts, delta_beta_0, gamma0, f_R, h_R);
    A_t_out_x = A_t_out_x+delta_z/6*(K1_x+2*K2_x+2*K3_x+K4_x);
    A_t_out_y = A_t_out_y+delta_z/6*(K1_y+2*K2_y+2*K3_y+K4_y);
                                                    
    %%Dispersion

    A_f_out_x = ifft(A_t_out_x);
    A_f_out_y = ifft(A_t_out_y);
    A_f_out_x = D_f_x.*A_f_out_x;
    A_f_out_y = D_f_y.*A_f_out_y;
    A_t_out_x = fft(A_f_out_x);
    A_t_out_y = fft(A_f_out_y);

    % Calcul du FWHM
    fwhm_x(m) = fwhm(abs(A_t_out_x).^2, t);
    fwhm_y(m) = fwhm(abs(A_t_out_y).^2, t);
        
    %Saving some data for the movie  
    
    position(m) = delta_z/2+m*delta_z;   
                    
    %Saving different parameter at each step
%%%%        
    if(mod(m,skip)==0 && aviobj ~= 0)
        l = l+1;
        f_temp_x = inst_freq(t,A_t_out_x,n_pts);
        f_temp_y = inst_freq(t,A_t_out_y,n_pts);
            
        for p=1:n_pts
            
            signal_x(l,p)=abs(A_t_out_x(p)).^2;
            f_inst_x(l,p) = f_temp_x(p);
            spectrum_x(l,p)=abs(A_f_out_x(p)).^2;
            
            signal_y(l,p)=abs(A_t_out_y(p)).^2;
            f_inst_y(l,p) = f_temp_y(p);
            spectrum_y(l,p)=abs(A_f_out_y(p)).^2;

        end
                       
        %energy(l)=E;
        %avg_power(l)=energy(l)/range_t;
        zed(l)=(m-0.5)*delta_z;
        lmax=l;
    end
%%%%%

end


%%Nonlinearity only on last half step

z = L-delta_z/2;

%Nonlinearity
                
[K1_x K1_y] = Nonlinear_F_pol(t, z, A_t_out_x, A_t_out_y, n_pts, delta_beta_0, gamma0, f_R, h_R);
[K2_x K2_y] = Nonlinear_F_pol(t, z+0.5*delta_z, A_t_out_x+0.5.*K1_x.*delta_z, A_t_out_y+0.5.*K1_y.*delta_z, n_pts, delta_beta_0, gamma0, f_R, h_R);
[K3_x K3_y] = Nonlinear_F_pol(t, z+0.5*delta_z, A_t_out_x+0.5.*K2_x.*delta_z, A_t_out_y+0.5.*K2_y.*delta_z, n_pts, delta_beta_0, gamma0, f_R, h_R);
[K4_x K4_y] = Nonlinear_F_pol(t, z+delta_z, A_t_out_x+K3_x.*delta_z, A_t_out_y+K3_y.*delta_z, n_pts, delta_beta_0, gamma0, f_R, h_R);
A_t_out_x = A_t_out_x+delta_z/6*(K1_x+2*K2_x+2*K3_x+K4_x);
A_t_out_y = A_t_out_y+delta_z/6*(K1_y+2*K2_y+2*K3_y+K4_y);
    
%%Dispersion on last half step

A_f_out_x = ifft(A_t_out_x);
A_f_out_y = ifft(A_t_out_y);
A_f_out_x = sqrt(D_f_x).*A_f_out_x;
A_f_out_y = sqrt(D_f_y).*A_f_out_y;
A_t_out_x = fft(A_f_out_x);
A_t_out_y = fft(A_f_out_y);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Preparing some vectors for the graphs

f_ord = ordonner_vect_reel(f,n_pts);
    
lambda_0_nm = 3000; %Reference wavelength (nm)
f_0 = c/(lambda_0_nm*1e-9); %Reference frequency
lambda_nm_ord = 3e8./(f_ord+f_0)*1e9;

if(aviobj ~= 0)

    for k = 1:lmax
        spectrum_ord_x(k,:) = ordonner_vect_reel(spectrum_x(k,:),n_pts);
        spectrum_ord_y(k,:) = ordonner_vect_reel(spectrum_y(k,:),n_pts);
    end

    %To generate a movie
    
    screen_size = get(0, 'ScreenSize');
    h = figure(4);
    set(h, 'Position', [0 0 screen_size(3)*9/10 screen_size(4)*9/10 ] );
    
    for k = 1:lmax
    
        max_P = max(max(signal_x));
        max_C = max(max(f_inst_x));
        max_S = max(max(spectrum_ord_x));
        
        subplot(3,1,1);
        plot(t/1e-12,signal_x(k,:),t/1e-12,signal_y(k,:),'Linewidth',2);
        ylim([0 2*max_P]);
        title(['Propagation distance = ',num2str(zed(k)),' m']);
        xlabel('t [ps]');
        ylabel('P [W]');
                
        subplot(3,1,2);
        plot(t/1e-12,f_inst_x(k,:)/1e12,t/1e-12,f_inst_y(k,:)/1e12,'Linewidth',2);
        ylim([-2*max_C/1e12 2*max_C/1e12]);
        xlabel('t [ps]');
        ylabel('f [THz]');
    
        subplot(3,1,3);
        plot(f_ord/1e12,spectrum_ord_x(k,:),f_ord/1e12,spectrum_ord_y(k,:),'Linewidth',2);
        ylim([0 2*max_S]);
        xlabel('f [THz]');
        ylabel('S [a. u.]');
        legend('x-pol','y-pol');
    
        pause(0.1);
        writeVideo(aviobj,getframe(h));
    end
    close(h);

    %To generate a pcolor evolution graph

    if(evolgraph == 1)
        
        figure;
        
        subplot(1,2,1);
        lIT = 10*log10(signal_x);
        mlIT = max(max(lIT));
        pcolor(t/1e-12, zed, lIT);
        caxis([mlIT-40.0, mlIT]);
        shading interp;
        colormap jet;
        xlabel('t [ps]'); ylabel('z [m]');

        subplot(1,2,2);
        lIW = 10*log10(spectrum_ord_x);
        mlIW = max(max(lIW));
        pcolor(f_ord/1e12, zed, lIW);
        caxis([mlIW-40.0, mlIW]);
        shading interp;
        colormap jet;
        xlabel('f [THz]'); ylabel('z [m]');

        savefig('C:\Users\Alexa\Documents\Maitrise\Simulations\FiberPropagation\simresults\Test_evolution');
    
    end

end




