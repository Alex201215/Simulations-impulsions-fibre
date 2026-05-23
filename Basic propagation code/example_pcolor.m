%%Propagation function

function [Z, A_t_vsZ, A_f_vsZ] = prop_nogain(nsaves,n_pts,t,f,A_t,flength,betatilde,alpha,Aeff,gammabar,f_R, h_R);

%Output
%Z: z vlaues where the filed was saved
%A_t_vsZ: signal in time at the corresponding Z positions
%A_f_vsZ: signal in frequency at the corresponding Z positions

%Define the grid in z
Z = ...

%Solve along z, whatever the method and produce matrices representing
%temporal and spectral data along z (associated with index i)

A_f_vsZ(i,:) = ...
A_t_vsZ(i,:) = ...

%%Main function

%Define the time, frequency and wavelength vectors

t = ...
f = ...
lambda = ...

%Call the propagation function

[Z, A_t_vsZ, A_f_vsZ] = prop_nogain(nsaves,n_pts,t,f,A_t_ZFG,l1_IFG,betatilde_IFG,alpha_s_IFG,Aeff_IFG,gammabar_IFG,f_R_IFG, h_R_IFG);

%Compute the power from A_t_vsZ
for k=1:1:nsaves
    power_vsZ(k,:)=abs(A_t_vsZ(k,:)).^2;
end

%Compute the power spectrum from A_f_vsZ

for k=1:1:nsaves
    spec_vsZ(k,:)=abs(A_f_vsZ(k,:)).^2;
end
    
%Plot the temporal evolution in a pcolor graph

figure(1);
lIT = 10*log10(power_vsZ); % log scale temporal intensity
mlIT = max(max(lIT)); % max value, for scaling plot  
pcolor(t/1e-12, Z, lIT); % plot as pseudocolor map
caxis([mlIT-40.0, mlIT]); %xlim([-0.5,5]);
%caxis([2, 5]);
shading interp;
colormap jet;
xlabel('t [ps]'); ylabel('z [m]');

%Plot the spectral evolution in a pcolor graph

figure(2);
lIW = 10*log10(spec_vsZ); % log scale convoluted spectral intensity
mlIW = max(max(lIW)); % max value, for scaling plot
%iis = (lambda_um>2.5 & lambda_um<5.0); % wavelength grid
%pcolor(lambda_um(iis), Z, lIW(:,iis)); % plot as pseudocolor map
pcolor(lambda, Z, lIW); % plot as pseudocolor map
caxis([mlIW-40.0, mlIW]);
%caxis([-10, 5]);
shading interp;
colormap jet;
xlabel('\lambda [m]'); ylabel('z [m]');

    



