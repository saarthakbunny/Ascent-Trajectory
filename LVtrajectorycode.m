%% =========================================================
%  3-DOF Launch Vehicle Trajectory Simulator
%  Following professor's roadmap exactly
%  Vehicle : 2-stage liquid | 1000 kg payload | 600 km orbit
%  Launch  : Sriharikota (SDSC-SHAR)
% =========================================================
clear; clc; close all;

%% -------------------------------------------------------
%  STEP 1 : INITIALIZE ALL VARIABLES
% -------------------------------------------------------

%-- Earth constants --
mu    = 3.986004418e14;   % [m^3/s^2]
RE    = 6378137.0;        % [m]
RP    = 6356752.3142;     % [m]
wE    = 7.2921159e-5;     % [rad/s]
J2    = 1.08263e-3;
g0    = 9.80665;
R_air = 287.05;
gam   = 1.4;
k_geo = (RE/RP)^2;

%-- (b) Launch pad parameters --
phi_L = deg2rad(13.7199);  % geodetic latitude  [rad]
lam_L = deg2rad(80.2304);  % geocentric longitude [rad]
Az_L  = deg2rad(90.0);     % launch azimuth (east) [rad]
h_pad = 12.0;              % [m]

%-- (a) Initial mass --
mp1 = 52100;  md1 = 7106;   % Stage 1 propellant & dry [kg]
mp2 = 9500;   md2 = 1294;   % Stage 2 propellant & dry [kg]
m_PL   = 1000;              % payload [kg]
m_fair = 200;               % fairing [kg]
m      = mp1+md1+mp2+md2+m_PL+m_fair;  % liftoff mass

%-- (e) Thrust profile --
T1  = 980e3;   Isp1 = 300;   Ae1 = 1.20;  % Stage 1
T2  = 90e3;    Isp2 = 340;   Ae2 = 0.30;  % Stage 2

%-- (f) Propellant mass flow rates & burn times --
mdot1 = T1/(Isp1*g0);   tb1 = mp1/mdot1;
mdot2 = T2/(Isp2*g0);   tb2 = mp2/mdot2;

%-- Mission timeline --
t_kick  = 8;              % kickturn start
t_grav  = 15;             % gravity turn start
t_meco  = tb1;            % MECO (S1 exhausted)
t_sep1  = t_meco + 5;
t_seig  = t_meco + 10;    % Stage 2 ignition
t_fair  = t_meco + 20;    % fairing jettison
t_seco  = t_seig + tb2;   % SECO (S2 exhausted)
t_end   = t_seco + 20;

fprintf('Stage 1: mdot=%.2f kg/s  burn=%.1f s  MECO=%.1f s\n',mdot1,tb1,t_meco);
fprintf('Stage 2: mdot=%.2f kg/s  burn=%.1f s  SECO=%.1f s\n',mdot2,tb2,t_seco);
fprintf('Liftoff mass = %.0f kg\n\n',m);

%-- (h) Vehicle dimensions (L/D = 13) --
D_ref  = 2.2;              % diameter [m]
S_ref  = pi*(D_ref/2)^2;   % reference area [m^2]
R_nose = 0.5;              % nose radius [m]
L_veh  = 13 * D_ref;       % total length [m]

%-- (g) IL matrix : LPI -> ECI (Eq 3.4) --
R1 = @(a)[1 0 0;0 cos(a) sin(a);0 -sin(a) cos(a)];
R2 = @(a)[cos(a) 0 -sin(a);0 1 0;sin(a) 0 cos(a)];
R3 = @(a)[cos(a) sin(a) 0;-sin(a) cos(a) 0;0 0 1];
IL = R2(-pi/2)*R1(-Az_L)*R2(-phi_L)*R3(lam_L);  % LPI->ECI

%-- (m) Initial radius vector (ECI) --
R_phi = RE/sqrt(1+(k_geo-1)*sin(phi_L)^2);
r0    = (R_phi+h_pad)*[cos(phi_L)*cos(lam_L);
                        cos(phi_L)*sin(lam_L);
                        sin(phi_L)];

%-- (k) Initial velocity (Earth rotation) --
wE_v = [0;0;wE];
v0   = cross(wE_v, r0);

%-- (c,d) Initial aero and Euler angles --
% Euler angles
theta = 90;   % pitch [deg]  — pointing straight up
psi   = 0;    % yaw   [deg]
phi   = 0;    % roll  [deg]
% Aero angles
alpha = 0;    % angle of attack [deg]
beta  = 0;    % sideslip [deg]
sigma = 0;    % bank [deg]

%-- (l) Initial acceleration --
r  = r0;
v  = v0;
Gi = gravity(r, mu, RE, J2);   % gravitational acceleration [m/s^2]

%-- (i,j) Nozzle & CG (for reference, not used in 3DOF force calc) --
% Hcg changes with propellant burn — not needed for point-mass 3DOF
% Nozzle exit diameter estimated from Ae
D_nozzle = 2*sqrt(Ae1/pi);     % Stage 1 nozzle exit diameter [m]

%-- Integration setup --
dt = 0.1;                 % time step [s]
N  = round(t_end/dt)+1;
t_h = (0:N-1)*dt;

% Pre-allocate history arrays
rX=zeros(1,N); rY=zeros(1,N); rZ=zeros(1,N);
vX=zeros(1,N); vY=zeros(1,N); vZ=zeros(1,N);
m_h=zeros(1,N);
theta_h=zeros(1,N); psi_h=zeros(1,N); phi_h=zeros(1,N);
alpha_h=zeros(1,N); beta_h=zeros(1,N);
phase_h=zeros(1,N);

% Set t=0 values
rX(1)=r(1); rY(1)=r(2); rZ(1)=r(3);
vX(1)=v(1); vY(1)=v(2); vZ(1)=v(3);
m_h(1)=m;
theta_h(1)=theta; psi_h(1)=psi; phi_h(1)=phi;

%% -------------------------------------------------------
%  STEP 2 : SIMULATION LOOP
%  Loop terminates when t_end is reached (objective met =
%  FPA~0 at 600 km, tuned by pitch rates below)
% -------------------------------------------------------

%-- Pitch rates for post-gravity-turn segments (tuned by optimizer) --
%   Segment A : t_grav_end -> MECO      (late S1 burn)
%   Segment B : SEIG       -> t_rc      (early S2)
%   Segment C : t_rc       -> SECO      (late S2)
%   We run a simple bisection optimizer on pr_A to get FPA->0 at SECO

t_grav_end = 80;   % gravity turn ends here
t_rc       = t_seig + 310;  % rate change mid S2

% Quick optimizer: sweep pr_A and binary-search pr_C
pr_A = -0.10;
pr_B = -0.05;
pr_C = -0.02;

fprintf('Tuning pitch rates...\n');
[pr_A, pr_B, pr_C] = tune_pitch_rates(pr_A, pr_B, pr_C, ...
    r0, v0, theta, psi, phi, m, ...
    IL, wE_v, mu, RE, RP, k_geo, J2, g0, R_air, gam, ...
    S_ref, R_nose, T1, Ae1, mdot1, mp1, md1, ...
    T2, Ae2, mdot2, mp2, md2, m_PL, m_fair, ...
    t_kick, t_grav, t_grav_end, t_meco, t_sep1, t_seig, t_fair, ...
    t_rc, t_seco, 0.5);

fprintf('Tuned: pr_A=%.5f  pr_B=%.5f  pr_C=%.5f deg/s\n\n',pr_A,pr_B,pr_C);

%-- Main loop --
fprintf('Running full simulation (RK4, dt=%.1fs)...\n', dt);

for i = 1:N-1
    ti = t_h(i);
    ri = [rX(i);rY(i);rZ(i)];
    vi = [vX(i);vY(i);vZ(i)];
    mi = m_h(i);
    si = [theta_h(i);psi_h(i);phi_h(i)];   % Euler angles

    %% STEP 3 : RK4 for r and v, and attitude
    k1 = deriv(ti,    ri,       vi,       si,      mi,     pr_A,pr_B,pr_C, ...
               IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
               T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
               m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
               t_sep1,t_seig,t_fair,t_rc,t_seco);

    k2 = deriv(ti+dt/2, ri+dt/2*k1.dr, vi+dt/2*k1.dv, si+dt/2*k1.ds, ...
               max(mi+dt/2*k1.dm,m_PL), pr_A,pr_B,pr_C,...
               IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
               T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
               m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
               t_sep1,t_seig,t_fair,t_rc,t_seco);

    k3 = deriv(ti+dt/2, ri+dt/2*k2.dr, vi+dt/2*k2.dv, si+dt/2*k2.ds, ...
               max(mi+dt/2*k2.dm,m_PL), pr_A,pr_B,pr_C,...
               IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
               T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
               m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
               t_sep1,t_seig,t_fair,t_rc,t_seco);

    k4 = deriv(ti+dt, ri+dt*k3.dr, vi+dt*k3.dv, si+dt*k3.ds, ...
               max(mi+dt*k3.dm,m_PL), pr_A,pr_B,pr_C,...
               IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
               T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
               m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
               t_sep1,t_seig,t_fair,t_rc,t_seco);

    ri1 = ri + (dt/6)*(k1.dr + 2*k2.dr + 2*k3.dr + k4.dr);
    vi1 = vi + (dt/6)*(k1.dv + 2*k2.dv + 2*k3.dv + k4.dv);
    si1 = si + (dt/6)*(k1.ds + 2*k2.ds + 2*k3.ds + k4.ds);
    mi1 = max(mi + (dt/6)*(k1.dm+2*k2.dm+2*k3.dm+k4.dm), m_PL);

    rX(i+1)=ri1(1); rY(i+1)=ri1(2); rZ(i+1)=ri1(3);
    vX(i+1)=vi1(1); vY(i+1)=vi1(2); vZ(i+1)=vi1(3);
    m_h(i+1) = mi1;
    theta_h(i+1)=si1(1); psi_h(i+1)=si1(2); phi_h(i+1)=si1(3);
    phase_h(i+1) = k1.phase;
end

fprintf('Simulation complete.\n\n');

%% -------------------------------------------------------
%  STEP 4 : ALL PARAMETERS FROM UPDATED r AND v
% -------------------------------------------------------
r_mag = sqrt(rX.^2+rY.^2+rZ.^2);
v_mag = sqrt(vX.^2+vY.^2+vZ.^2);

% Geocentric latitude
lat_gc = rad2deg(asin(rZ./r_mag));

% Geodetic latitude
lat_gd = rad2deg(atan(k_geo*tan(deg2rad(lat_gc))));

% Inertial longitude
lon_in = rad2deg(atan2(rY,rX));

% Relative longitude (ECR)
lon_re = lon_in - rad2deg(wE*t_h);

% Altitude
R_lat = RE./sqrt(1+(k_geo-1)*sind(lat_gc).^2);
alt   = r_mag - R_lat;

% Earth-relative velocity
vE_mat = cross(repmat(wE_v,1,N),[rX;rY;rZ]);
vrel   = [vX;vY;vZ] - vE_mat;
vrel_mag = sqrt(sum(vrel.^2,1));

% Inertial flight path angle
vr_i  = (rX.*vX+rY.*vY+rZ.*vZ)./r_mag;
vh_i  = sqrt(max(v_mag.^2-vr_i.^2,0));
fpa_i = rad2deg(atan2(vr_i,vh_i));

% Earth-relative flight path angle
vr_r  = sum(vrel.*[rX;rY;rZ],1)./r_mag;
vh_r  = sqrt(max(vrel_mag.^2-vr_r.^2,0));
fpa_r = rad2deg(atan2(vr_r,vh_r));

% Inertial velocity azimuth
az_i = zeros(1,N);
az_r = zeros(1,N);
for i=1:N
    rh = [rX(i);rY(i);rZ(i)]/r_mag(i);
    E  = cross([0;0;1],rh); E=E/norm(E);
    Nv = cross(rh,E);
    vi_vec = [vX(i);vY(i);vZ(i)];
    vr_vec = vrel(:,i);
    az_i(i) = rad2deg(atan2(dot(vi_vec,E),dot(vi_vec,Nv)));
    az_r(i) = rad2deg(atan2(dot(vr_vec,E),dot(vr_vec,Nv)));
end

% Dynamic pressure (q) and heat flux (Q)
q_dyn = zeros(1,N);
hflux = zeros(1,N);
for i=1:N
    [~,rho,~] = atm_isa(alt(i),g0,R_air);
    q_dyn(i)  = 0.5*rho*vrel_mag(i)^2;
    hflux(i)  = stag_heatflux(vrel_mag(i),rho,R_nose);
end

%-- Print summary --
fprintf('=== Results at SECO (t=%.1f s) ===\n',t_seco);
idx_seco = round(t_seco/dt)+1;
fprintf('Altitude       : %.2f km\n', alt(idx_seco)/1e3);
fprintf('Inertial speed : %.3f km/s\n', v_mag(idx_seco)/1e3);
fprintf('Target circ.   : %.3f km/s\n', sqrt(mu/(RE+600e3))/1e3);
fprintf('Inertial FPA   : %.4f deg\n', fpa_i(idx_seco));
[qm,iqm]=max(q_dyn);
fprintf('Max-Q          : %.2f kPa at t=%.1f s\n\n',qm/1e3,t_h(iqm));

%% -------------------------------------------------------
%  PLOTS — all parameters required by assignment
% -------------------------------------------------------
figure('Name','ECI Position','NumberTitle','off');
subplot(3,1,1); plot(t_h,rX/1e3,'b','LineWidth',1.5); grid on; ylabel('r_X (km)'); title('ECI Position');
subplot(3,1,2); plot(t_h,rY/1e3,'r','LineWidth',1.5); grid on; ylabel('r_Y (km)');
subplot(3,1,3); plot(t_h,rZ/1e3,'g','LineWidth',1.5); grid on; ylabel('r_Z (km)'); xlabel('Time (s)');

figure('Name','ECI Velocity','NumberTitle','off');
subplot(3,1,1); plot(t_h,vX/1e3,'b','LineWidth',1.5); grid on; ylabel('V_X (km/s)'); title('ECI Velocity');
subplot(3,1,2); plot(t_h,vY/1e3,'r','LineWidth',1.5); grid on; ylabel('V_Y (km/s)');
subplot(3,1,3); plot(t_h,vZ/1e3,'g','LineWidth',1.5); grid on; ylabel('V_Z (km/s)'); xlabel('Time (s)');

figure('Name','Latitudes','NumberTitle','off');
plot(t_h,lat_gc,'b','LineWidth',1.5); hold on;
plot(t_h,lat_gd,'r--','LineWidth',1.5); grid on;
legend('Geocentric','Geodetic','Location','best');
ylabel('Latitude (deg)'); xlabel('Time (s)'); title('Geocentric & Geodetic Latitude');

figure('Name','Longitudes','NumberTitle','off');
plot(t_h,lon_in,'b','LineWidth',1.5); hold on;
plot(t_h,lon_re,'r--','LineWidth',1.5); grid on;
legend('Inertial (ECI)','Relative (ECR)','Location','best');
ylabel('Longitude (deg)'); xlabel('Time (s)'); title('Inertial & Relative Longitude');

figure('Name','Altitude','NumberTitle','off');
plot(t_h,alt/1e3,'k','LineWidth',2); grid on;
yline(600,'r--','LineWidth',1.2,'Label','Target 600 km');
ylabel('Altitude (km)'); xlabel('Time (s)'); title('Altitude vs Time');

figure('Name','Flight Path Angles','NumberTitle','off');
plot(t_h,fpa_i,'b','LineWidth',1.5); hold on;
plot(t_h,fpa_r,'r--','LineWidth',1.5); grid on;
yline(0,'k:','LineWidth',1);
legend('Absolute (inertial)','Relative (Earth)','Location','best');
ylabel('FPA (deg)'); xlabel('Time (s)'); title('Flight Path Angles');

figure('Name','Velocity Azimuths','NumberTitle','off');
plot(t_h,az_i,'b','LineWidth',1.5); hold on;
plot(t_h,az_r,'r--','LineWidth',1.5); grid on;
legend('Absolute azimuth','Relative azimuth','Location','best');
ylabel('Azimuth (deg)'); xlabel('Time (s)'); title('Velocity Azimuths');

figure('Name','Dynamic Pressure','NumberTitle','off');
plot(t_h,q_dyn/1e3,'m','LineWidth',1.5); grid on;
xline(t_h(iqm),'k--','Label',sprintf('Max-Q = %.1f kPa',qm/1e3));
ylabel('q (kPa)'); xlabel('Time (s)'); title('Dynamic Pressure');

figure('Name','Heat Flux','NumberTitle','off');
plot(t_h,hflux,'Color',[0.8 0.2 0],'LineWidth',1.5); grid on;
ylabel('Heat flux (W/cm^2)'); xlabel('Time (s)'); title('Stagnation Point Heat Flux');

fprintf('All plots done.\n');

%% =======================================================
%%  LOCAL FUNCTIONS
%% =======================================================

function d = deriv(t, r, v, s, m, pr_A, pr_B, pr_C, ...
    IL, wE_v, mu, RE, RP, k_geo, J2, g0, R_air, gam, S_ref, R_nose, ...
    T1, Ae1, mdot1, mp1, md1, T2, Ae2, mdot2, mp2, md2, ...
    m_PL, m_fair, t_kick, t_grav, t_grav_end, t_meco, ...
    t_sep1, t_seig, t_fair, t_rc, t_seco)
% Returns struct with dr, dv, ds, dm and current phase

theta = s(1); psi = s(2); phi = s(3);   % Euler angles [deg]
r_mag = norm(r);

%-- STEP 4 (inside deriv): parameters from r and v --
alt = r_mag - RE;
[T_atm, rho, P_atm] = atm_isa(alt, g0, R_air);
a_snd    = sqrt(gam*R_air*T_atm);
v_rel    = v - cross(wE_v, r);
vrel_mag = norm(v_rel);
Mach     = vrel_mag/a_snd;

%-- STEP 5 : Check phase, set Euler angle rates --
%   Phase 1 : Vertical rise       t < t_kick
%   Phase 2 : Constant pitch down t_kick -> t_grav  (theta_dot = -1.5 deg/s)
%   Phase 3 : Gravity turn        t_grav -> t_grav_end  (aero steering: alpha=beta=0)
%   Phase 4 : Ascent beyond atm   t > t_grav_end  (Euler steering, pitch rates)

if t < t_kick
    % Phase 1 — vertical rise
    d.phase = 1;
    dtheta = 0; dpsi = 0; dphi = 0;

elseif t < t_grav
    % Phase 2 — constant pitch down (kickturn)
    d.phase = 2;
    dtheta = -1.5;   % [deg/s]
    dpsi = 0; dphi = 0;

elseif t < t_grav_end
    % Phase 3 — gravity turn (aero angle steering: alpha=beta=sigma=0)
    % Desired pitch = complement of inertial FPA
    % Compute inertial FPA from current v and r
    d.phase = 3;
    vr_comp   = dot(v,r)/r_mag;
    vh_comp   = norm(v - vr_comp*(r/r_mag));
    gamma_i   = rad2deg(atan2(vr_comp, vh_comp));
    theta_des = 90 - gamma_i;   % pitch from local vertical
    err       = theta_des - theta;
    dtheta    = sign(err)*min(abs(err)/0.2, 5.0);  % rate limited 5 deg/s
    dpsi = 0; dphi = 0;

else
    % Phase 4 — ascent beyond atmosphere (Euler angle steering)
    d.phase = 4;
    if t < t_meco
        dtheta = pr_A;   % Segment A: late S1
    elseif t < t_seig
        dtheta = 0;      % Coast between stages
    elseif t < t_rc
        dtheta = pr_B;   % Segment B: early S2
    elseif t <= t_seco
        dtheta = pr_C;   % Segment C: late S2
    else
        dtheta = 0;      % after SECO
    end
    dpsi = 0; dphi = 0;
end

%-- STEP 6 : Orientation known — transform thrust and drag to inertial frame --

% [LB] matrix : LPI -> Body  =  R1(phi)*R3(psi)*R2(theta)
th = deg2rad(theta); ps = deg2rad(psi); ph = deg2rad(phi);
LB = [cos(ps)*cos(th),             sin(ps),         -cos(ps)*sin(th);
     -cos(ph)*sin(ps)*cos(th)+sin(ph)*sin(th), cos(ph)*cos(ps), cos(ph)*sin(ps)*sin(th)+sin(ph)*cos(th);
      sin(ph)*sin(ps)*cos(th)+cos(ph)*sin(th),-sin(ph)*cos(ps),-sin(ph)*sin(ps)*sin(th)+cos(ph)*cos(th)];

% BL = LB'  (Body -> LPI),  then IL (LPI -> ECI)
BL = LB';

% --- Thrust ---
[T_vac, Ae, mdot_now, stage] = thrust_params(t, T1,Ae1,mdot1,T2,Ae2,mdot2,...
    t_meco,t_sep1,t_seig,t_seco);

prop_left = prop_remaining(m, stage, mp1,md1,mp2,md2,m_PL,m_fair);

if T_vac > 0 && prop_left > 0.5
    T_net   = max(T_vac - P_atm*Ae, 0);
    d.dm    = -mdot_now;
    F_T_body = [T_net; 0; 0];           % thrust along body x-axis
    F_T_I    = IL * BL * F_T_body;      % Body -> LPI -> ECI
else
    F_T_I = [0;0;0];
    d.dm  = 0;
end

% --- Drag (in ARV frame, along -vrel direction, transform to ECI) ---
CA = aero_CA(Mach);
F_drag_mag = 0.5*rho*vrel_mag^2*CA*S_ref;
if vrel_mag > 0.1
    F_A_I = -F_drag_mag*(v_rel/vrel_mag);  % opposes relative velocity
else
    F_A_I = [0;0;0];
end

%-- STEP 7 : Net acceleration, then dr/dt = v, dv/dt = a --
% (l) Updated gravity Gi
Gi = gravity(r, mu, RE, J2);

m_use = max(m, m_PL);
a_I   = Gi + (F_T_I + F_A_I)/m_use;

d.dr = v;
d.dv = a_I;
d.ds = [dtheta; dpsi; dphi];
end

% -------------------------------------------------------
function Gi = gravity(r, mu, RE, J2)
% J2 gravity in ECI
x=r(1); y=r(2); z=r(3); RI=norm(r);
c  = 1 + 1.5*J2*(RE/RI)^2;
z2 = (z/RI)^2;
Gi = [-mu*x/RI^3*(c*(1-5*z2));
      -mu*y/RI^3*(c*(1-5*z2));
      -mu*z/RI^3*(c*(3-5*z2))];
end

% -------------------------------------------------------
function [T_vac, Ae, mdot_now, stage] = thrust_params(t, ...
    T1,Ae1,mdot1,T2,Ae2,mdot2,t_meco,t_sep1,t_seig,t_seco)
if t < t_meco
    T_vac=T1; Ae=Ae1; mdot_now=mdot1; stage=1;
elseif t < t_seig
    T_vac=0;  Ae=0;   mdot_now=0;     stage=1;
elseif t < t_seco
    T_vac=T2; Ae=Ae2; mdot_now=mdot2; stage=2;
else
    T_vac=0;  Ae=0;   mdot_now=0;     stage=2;
end
end

% -------------------------------------------------------
function p = prop_remaining(m, stage, mp1,md1,mp2,md2,m_PL,m_fair)
if stage == 1
    p = m - (md1+mp2+md2+m_PL+m_fair);
else
    p = m - (md2+m_PL);
end
end

% -------------------------------------------------------
function CA = aero_CA(Mach)
M_d  = [0,   0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0];
CA_d = [0.30,0.32,0.65,0.62,0.55,0.45,0.38,0.30,0.30];
CA   = interp1(M_d, CA_d, min(Mach,6.0), 'linear', 0.30);
end

% -------------------------------------------------------
function [T_atm, rho, P] = atm_isa(alt_m, g0, R_air)
h  = max(alt_m, 0);
H  = [0,11000,20000,32000,47000,51000,71000];
T0 = [288.15,216.65,216.65,228.65,270.65,270.65,214.65];
L  = [-6.5e-3,0,1e-3,2.8e-3,0,-2.8e-3,-2e-3];
P0 = [101325,22632.1,5474.89,868.019,110.906,66.9389,3.95642];
if h>86000
    T_atm=186.87; P=0.3734*exp(-g0*(h-86000)/(R_air*186.87));
    rho=P/(R_air*T_atm); return;
end
idx=find(h>=H,1,'last'); if isempty(idx), idx=1; end
idx=min(idx,length(H));
dh=h-H(idx); T_atm=max(T0(idx)+L(idx)*dh,180);
if abs(L(idx))<1e-10
    P=P0(idx)*exp(-g0*dh/(R_air*T0(idx)));
else
    P=P0(idx)*(T_atm/T0(idx))^(-g0/(L(idx)*R_air));
end
rho=P/(R_air*T_atm);
end

% -------------------------------------------------------
function Q = stag_heatflux(v, rho, RN)
rho_sl=1.225; v0=7900;
if v < 2500
    Q=11030/sqrt(RN)*(rho/rho_sl)^0.5*(v/v0)^3.15;
else
    Q=18300/sqrt(RN)*rho^0.5*(v/1e4)^3.15;
end
Q=max(Q,0);
end

% -------------------------------------------------------
function [pr_A, pr_B, pr_C] = tune_pitch_rates(pr_A, pr_B, pr_C, ...
    r0, v0, theta, psi, phi, m0, ...
    IL, wE_v, mu, RE, RP, k_geo, J2, g0, R_air, gam, ...
    S_ref, R_nose, T1, Ae1, mdot1, mp1, md1, ...
    T2, Ae2, mdot2, mp2, md2, m_PL, m_fair, ...
    t_kick, t_grav, t_grav_end, t_meco, t_sep1, t_seig, t_fair, ...
    t_rc, t_seco, dt)

alt_tgt=600e3; fpa_tgt=0; w_f=1; w_a=1e-6;
step=0.2; fd=1e-4;

fprintf('%-4s  %-9s  %-9s  %-9s  %-9s  %-9s  %-10s\n',...
    'iter','pr_A','pr_B','pr_C','FPA(deg)','Alt(km)','Cost');

for iter=1:80
    [fc,ac]=quick_sim([pr_A,pr_B,pr_C],r0,v0,[theta;psi;phi],m0,...
        IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
        T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
        m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
        t_sep1,t_seig,t_fair,t_rc,t_seco,dt);

    ef=fc-fpa_tgt; ea=ac-alt_tgt;
    J=w_f*ef^2+w_a*ea^2;
    fprintf('%4d  %9.5f  %9.5f  %9.5f  %9.4f  %9.3f  %10.6f\n',...
        iter,pr_A,pr_B,pr_C,fc,ac/1e3,J);

    if J<1e-5, fprintf('Converged!\n'); break; end

    grad=zeros(1,3);
    pr_vec=[pr_A,pr_B,pr_C];
    for k=1:3
        pv=pr_vec; pv(k)=pv(k)+fd;
        [fp,ap]=quick_sim(pv,r0,v0,[theta;psi;phi],m0,...
            IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
            T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
            m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
            t_sep1,t_seig,t_fair,t_rc,t_seco,dt);
        Jp=w_f*(fp-fpa_tgt)^2+w_a*(ap-alt_tgt)^2;
        grad(k)=(Jp-J)/fd;
    end

    pn=max(min(pr_vec-step*grad,-0.001),-0.5);
    [fn,an]=quick_sim(pn,r0,v0,[theta;psi;phi],m0,...
        IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
        T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
        m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
        t_sep1,t_seig,t_fair,t_rc,t_seco,dt);
    Jn=w_f*(fn-fpa_tgt)^2+w_a*(an-alt_tgt)^2;

    if Jn<J
        pr_vec=pn; step=min(step*1.1,1.0);
    else
        step=step*0.5;
        if step<1e-8, break; end
    end
    pr_A=pr_vec(1); pr_B=pr_vec(2); pr_C=pr_vec(3);
end
end

% -------------------------------------------------------
function [fpa_out, alt_out] = quick_sim(pr_vec, r0, v0, s0, m0, ...
    IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
    T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
    m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
    t_sep1,t_seig,t_fair,t_rc,t_seco,dt)

pr_A=pr_vec(1); pr_B=pr_vec(2); pr_C=pr_vec(3);
r=r0; v=v0; s=s0; m=m0;
N=round(t_seco/dt)+1;

for i=1:N-1
    ti=(i-1)*dt;
    k1=deriv(ti,r,v,s,m,pr_A,pr_B,pr_C,...
        IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
        T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
        m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
        t_sep1,t_seig,t_fair,t_rc,t_seco);
    k2=deriv(ti+dt/2,r+dt/2*k1.dr,v+dt/2*k1.dv,s+dt/2*k1.ds,...
        max(m+dt/2*k1.dm,m_PL),pr_A,pr_B,pr_C,...
        IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
        T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
        m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
        t_sep1,t_seig,t_fair,t_rc,t_seco);
    k3=deriv(ti+dt/2,r+dt/2*k2.dr,v+dt/2*k2.dv,s+dt/2*k2.ds,...
        max(m+dt/2*k2.dm,m_PL),pr_A,pr_B,pr_C,...
        IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
        T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
        m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
        t_sep1,t_seig,t_fair,t_rc,t_seco);
    k4=deriv(ti+dt,r+dt*k3.dr,v+dt*k3.dv,s+dt*k3.ds,...
        max(m+dt*k3.dm,m_PL),pr_A,pr_B,pr_C,...
        IL,wE_v,mu,RE,RP,k_geo,J2,g0,R_air,gam,S_ref,R_nose,...
        T1,Ae1,mdot1,mp1,md1,T2,Ae2,mdot2,mp2,md2,...
        m_PL,m_fair,t_kick,t_grav,t_grav_end,t_meco,...
        t_sep1,t_seig,t_fair,t_rc,t_seco);

    r=r+(dt/6)*(k1.dr+2*k2.dr+2*k3.dr+k4.dr);
    v=v+(dt/6)*(k1.dv+2*k2.dv+2*k3.dv+k4.dv);
    s=s+(dt/6)*(k1.ds+2*k2.ds+2*k3.ds+k4.ds);
    m=max(m+(dt/6)*(k1.dm+2*k2.dm+2*k3.dm+k4.dm),m_PL);
end

rm=norm(r); vm=norm(v);
vr=(r'*v)/rm; vh=sqrt(max(vm^2-vr^2,0));
fpa_out=rad2deg(atan2(vr,vh));
lat_g=asin(r(3)/rm);
Rt=RE/sqrt(1+(k_geo-1)*sin(lat_g)^2);
alt_out=rm-Rt;
end


