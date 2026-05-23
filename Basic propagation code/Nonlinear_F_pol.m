%Nonlinear_F_pol

%Michel Olivier
%14/02/2021

%Function to calculate the nonlinear function to the right of vector NLSE.
%Note: we assume Raman cross polarization coupling to be negligible.

%%Input:
%t: time array
%A_x: complex array representing signal in x polarization in time
%A_y: complex array representing signal in y polarization in time
%n_pts: number of points in each array
%gamma0: Kerr nonlinear parameter at central wavelength
%f_R: Ramman fraction for the fiber material
%h_R: Complex Raman transfer function in frequency for the fiber material

%%Output:
%F_x: complex array representing the nonlinear function in x-pol on the RHS of vector NLS
%F_y: complex array representing the nonlinear function in y-pol on the RHS of vector NLS

function [F_x F_y] = Nonlinear_F_pol(t, z, A_x, A_y, n_pts, delta_beta_0, gamma0, f_R, h_R)

%Declaring arrays

P_x = zeros(1, n_pts);
P_y = zeros(1, n_pts);

F_x = complex(t);
F_y = complex(t);

%Generating F_x and F_y

P_x = abs(A_x).^2;
P_y = abs(A_y).^2;

Kerr_x = (1-f_R)*(P_x+2/3*P_y).*A_x+1/3*A_y.*A_y.*conj(A_x)*exp(-2*i*delta_beta_0*z);
Raman_x = f_R.*fft(h_R.*ifft(P_x)).*A_x;

Kerr_y = (1-f_R)*(P_y+2/3*P_x).*A_y+1/3*A_x.*A_x.*conj(A_y)*exp(2*i*delta_beta_0*z);
Raman_y = f_R.*fft(h_R.*ifft(P_y)).*A_y;

F_x = i*gamma0*(Kerr_x+Raman_x);
F_y = i*gamma0*(Kerr_y+Raman_y);

end