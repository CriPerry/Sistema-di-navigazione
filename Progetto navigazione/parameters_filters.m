%% Definizione simbolica grandezze

syms byas_gx byas_gy byas_gz w_x w_y w_z q_w q_x q_y q_z acc_b_x acc_b_y acc_b_z deltat veln_n veln_e veln_d lat lon alt time_sym

%% Base stations position (for the pos/vel correction measurements)

% In NED coordinates
P_base1_nav = [0; 0; 0];        % North [m], East [m], Down [m]
P_base2_nav = [20; 120; 10];
P_base3_nav = [80; 20; -10];
P_base4_nav = [70; 150; 20];

%% Sensor frequences and standard deviation

% Accelerometer
std_dev_accx = 0.02;  % [m/s^2] 
std_dev_accy = 0.02;  % [m/s^2]
std_dev_accz = 0.02;  % [m/s^2]
freq_acc = 50;  % [Hz]

% gyro
bias_gyro = [0.02 0.01 0.007];  % [m/s^2]
std_dev_gyro1 = 0.0001; % [rad/s]   
std_dev_gyro2 = 0.0001; % [rad/s]
std_dev_gyro3 = 0.0001; % [rad/s]
freq_gyro = 10;  % [Hz]

% Baro
std_dev_bar = 0.1;  % [m]
freq_bar = 5;  % [Hz]

% UWB
std_dev_UWB1 = 1e-5;  % [°]
std_dev_UWB2 = 1e-6;  % [°]
freq_UWB = freq_gyro;  % [Hz] 

% Magnetometer
std_dev_magx = 0.03;  % [rad]
std_dev_magy = 0.03;  % [rad]  
std_dev_magz = 0.03;  % [rad]  
freq_mag = 50;  % [Hz]


% KF sample time: Tf = 1/max(f_sens)
Tf = ST;  % [s]


%% Covariances matrices of process and measure noises

q_pos_1 = 1e-5;    % Position
q_pos_2 = 1e-10; 
q_pos_3 = 1e-10;
q_vel_1 = 1e-3;     % Velocity
q_vel_2 = 1e-3;
q_vel_3 = 1e-5;
q_acc_1 = 1e-5;     % Acceleration
q_acc_2 = 1e-5;
q_acc_3 = 1e-5;
q_bias_1 = 1e-12;   % Gyro Byass
q_bias_2 = 1e-12;  
q_bias_3 = 1e-12;
q_quat_1 = 1e-12;   % Quaternions
q_quat_2 = 1e-12;
q_quat_3 = 1e-12;
q_quat_4 = 1e-12;
q_omega_1 = 1e-10;  % Angular rate
q_omega_2 = 1e-10;
q_omega_3 = 1e-10;

% covariance matrix

Q_att = diag([q_quat_1,q_quat_2,q_quat_3,q_quat_4,q_omega_1,q_omega_2,q_omega_3,q_bias_1,q_bias_2,q_bias_3]);
Q_pv = diag([q_acc_1,q_acc_2,q_acc_3,q_vel_1,q_vel_2,q_vel_3,q_pos_1,q_pos_2,q_pos_3]);

% measure covariance
UWB_cov = [std_dev_UWB1^2 std_dev_UWB2^2];

BARO_cov = std_dev_bar^2;

ACC_cov = [std_dev_accx^2 std_dev_accy^2 std_dev_accz^2];

MAG_cov = [std_dev_magx^2, std_dev_magy^2, std_dev_magz^2];

GYRO_cov = [std_dev_gyro1^2 std_dev_gyro2^2 std_dev_gyro3^2];

%% F calculation

% W_IE_N computation
theta = W_IE_I*time_sym;
C_IN = [-sin(lat)*cos(lon+theta) -sin(lat)*sin(lon+theta) cos(lat);
       -sin(lon+theta)                cos(lon+theta)          0;
       -cos(lat)*cos(lon+theta) -cos(lat)*sin(lon+theta) -sin(lat)];
W_ie_n = C_IN * [0;0;W_IE_I];

% W_EN_N computation
R_norm = re/sqrt(1-e2*(sin(lat))^2);
R_merid = R_norm * (1-e2)/(1-e2*(sin(lat))^2)^2;

W_EN_N = [veln_e/(R_norm+alt);  -veln_n/(R_merid+alt);   -veln_e*tan(lat)/(R_norm+alt)];

% Gravity Computation in navigation frame
R = re/(1+1/f+m-2/f*(sin(lat)^2));
g_n = [0;0;g_w0*((1+g_w1*(sin(lat))^2) / sqrt(1-e2*(sin(lat))^2)) - 2*g_w0*alt/R];

% acceleration contribution (coriolis and centripetal) in navigation frame
acc_extra = cross((2*W_ie_n + W_EN_N)',[veln_n, veln_e, veln_d]);

R_NB = [q_w^2+q_x^2-q_y^2-q_z^2,  2*(q_x*q_y-q_w*q_z),        2*(q_x*q_z+q_w*q_y);
              2*(q_x*q_y+q_w*q_z),      q_w^2-q_x^2+q_y^2-q_z^2,    2*(q_y*q_z-q_w*q_x);
              2*(q_x*q_z-q_w*q_y),      2*(q_y*q_z+q_w*q_x),        q_w^2-q_x^2-q_y^2+q_z^2];
acc_nn = R_NB' * [acc_b_x; acc_b_y; acc_b_z];

% acceleration update
acc_n_next = acc_nn + g_n - acc_extra';

% position variation in geodetic coordinates
dlat = veln_n / (R_merid + alt);
dlon = veln_e / ((R_norm + alt)* cos(lat));
dh = -veln_d;

% attitude variation
d_angle = [ w_x,  w_y,  w_z] .* deltat;
delta_q = [cos(d_angle(1)/2)*cos(d_angle(2)/2)*cos(d_angle(3)/2)+sin(d_angle(1)/2)*sin(d_angle(2)/2)*sin(d_angle(3)/2);
           sin(d_angle(1)/2)*cos(d_angle(2)/2)*cos(d_angle(3)/2)-cos(d_angle(1)/2)*sin(d_angle(2)/2)*sin(d_angle(3)/2);
           cos(d_angle(1)/2)*sin(d_angle(2)/2)*cos(d_angle(3)/2)+sin(d_angle(1)/2)*cos(d_angle(2)/2)*sin(d_angle(3)/2);
           cos(d_angle(1)/2)*cos(d_angle(2)/2)*sin(d_angle(3)/2)-sin(d_angle(1)/2)*sin(d_angle(2)/2)*cos(d_angle(3)/2)];
delta_q = delta_q';

% Attitude quaternion update
new_quat = [ q_w*delta_q(1)- q_x*delta_q(2)- q_y*delta_q(3)- q_z*delta_q(4);
             q_w*delta_q(2)+ q_x*delta_q(1)+ q_y*delta_q(4)- q_z*delta_q(3);
             q_w*delta_q(3)- q_x*delta_q(4)+ q_y*delta_q(1)+ q_z*delta_q(2);
             q_w*delta_q(4)+ q_x*delta_q(3)- q_y*delta_q(2)+ q_z*delta_q(1)];

q_w_sym = new_quat(1);
q_x_sym = new_quat(2);
q_y_sym = new_quat(3);
q_z_sym = new_quat(4);

wx_sym = w_x;
wy_sym = w_y;
wz_sym = w_z;

bgx_sym = byas_gx;
bgy_sym = byas_gy;
bgz_sym = byas_gz;

vel_sym_n = veln_n + acc_n_next(1)*deltat;
vel_sym_e = veln_e + acc_n_next(2)*deltat;
vel_sym_d = veln_d + acc_n_next(3)*deltat;

lat_sym = lat + (dlat * deltat);
lon_sym = lon + (dlon * deltat);
h_sym = alt + dh * deltat;

accx_sym = acc_b_x;
accy_sym = acc_b_y;
accz_sym = acc_b_z;

% Jacobians computation
Jacob_lat = jacobian(lat_sym,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_lon = jacobian(lon_sym,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_h = jacobian(h_sym,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_veln = jacobian(vel_sym_n,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_vele = jacobian(vel_sym_e,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_veld = jacobian(vel_sym_d,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_accx = jacobian(accx_sym,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_accy = jacobian(accy_sym,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_accz = jacobian(accz_sym,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);

Jacob_qw = jacobian(q_w_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_qx = jacobian(q_x_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_qy = jacobian(q_y_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_qz = jacobian(q_z_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_wx = jacobian(wx_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_wy = jacobian(wy_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_wz = jacobian(wz_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_bx = jacobian(bgx_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_by = jacobian(bgy_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_bz = jacobian(bgz_sym,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);



Jacob_F_pv = [
        Jacob_accx;
        Jacob_accy;
        Jacob_accz;
        Jacob_veln;
        Jacob_vele;
        Jacob_veld;
        Jacob_lat;
        Jacob_lon;
        Jacob_h
];

Jacob_F_att = [ Jacob_qw;
                Jacob_qx;
                Jacob_qy;
                Jacob_qz;
                Jacob_wx;
                Jacob_wy;
                Jacob_wz;
                Jacob_bx;
                Jacob_by;
                Jacob_bz];
F_func_att = matlabFunction(Jacob_F_att,'File','F_att_matrix','Vars',{q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz,deltat,time_sym});
F_func_pv = matlabFunction(Jacob_F_pv,'file','F_pv_matrix', 'Vars', {acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt,q_w,q_x,q_y,q_z,deltat,time_sym});

%% H calculation

% gyroscope measure
gyro_x = w_x + byas_gx;
gyro_y = w_y + byas_gy;
gyro_z = w_z + byas_gz;

% magnetometer measure
mag_sym_1 = 0.24*( q_w^2 +  q_x^2 -  q_y^2 -  q_z^2)+ 2*0.40*( q_w* q_y +  q_x* q_z);
mag_sym_2 = 2*0.40 *( q_y* q_z -  q_w* q_x) + 2*0.24*( q_w* q_z +  q_x* q_y);
mag_sym_3 = 0.40*( q_w^2 -  q_x^2 -  q_y^2 +  q_z^2) +2*0.24 *( q_z* q_x -  q_w* q_y);

% accelerometer measure
accel_x = acc_b_x;
accel_y = acc_b_y;
accel_z = acc_b_z;

% UWB measure
UWB_lat = lat;
UWB_lon = lon;
UWB_h = alt;

% Jacobian computation
Jacob_UWBlat = jacobian(UWB_lat,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_UWBlon = jacobian(UWB_lon,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_UWBh = jacobian(UWB_h,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_acelx = jacobian(accel_x,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_acely = jacobian(accel_y,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);
Jacob_acelz = jacobian(accel_z,[acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt]);


Jacob_gyrox = jacobian(gyro_x,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_gyroy = jacobian(gyro_y,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_gyroz = jacobian(gyro_z,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_magx = jacobian(mag_sym_1,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_magy = jacobian(mag_sym_2,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);
Jacob_magz = jacobian(mag_sym_3,[q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz]);


Jacob_H_pv = [
        Jacob_UWBlat;
        Jacob_UWBlon;
        Jacob_UWBh;
        Jacob_acelx;
        Jacob_acely;
        Jacob_acelz;
];

Jacob_H_att = [
        Jacob_magx;
        Jacob_magy;
        Jacob_magz;
        Jacob_gyrox;
        Jacob_gyroy;
        Jacob_gyroz
    ];

H_func_pv = matlabFunction(Jacob_H_pv,'file','H_pv_matrix', 'Vars', {acc_b_x,acc_b_y,acc_b_z,veln_n,veln_e,veln_d,lat,lon,alt});
H_func_att = matlabFunction(Jacob_H_att, 'File','H_att_matrix', 'Vars',{q_w,q_x,q_y,q_z,w_x, w_y, w_z, byas_gx,byas_gy,byas_gz});