%% Script Matlab for waypoints generation
%  It provides the waypoints for the trajectory_gen.m script

clc, clear all, close all
format long

traj_sel = 1;  % select '1' or '2'

ST = 1/100; % Sample time


%% WGS-84 parameter

global re rp e2 ep2

re = 6378137;                   % Semimajor axis [m]
rp = 6356752.314245;            % Semiminor axis [m]
e2 = 0.00669437999013;          % Squared eccentricity
ep2 = (re^2 - rp^2) / rp^2;     % Second order eccentricity
f = 298.257223563;              % flattening
m = 3.44*10^(-3); 
g_w0 = 9.7803267714;            % gravity at equator [m/s^2]
g_w1 = 0.00193185138639;        % gravity formula costant
W_IE_I = 7.292115 *10^-5;       % ECEF absolute angular velocity in ECI [rad/s]


%% NED origin in geodetic coordinates(lat, lon, alt) = [°,°,m]

NED0_lat = 42;                          % [°] Nord
NED0_lon = 10;                          % [°] Est
NED0_alt = 20;                          % altitude [m]
NED0 = [NED0_lat; NED0_lon; NED0_alt];

ECEF0 = rot_geod2ecef(NED0);            % NED origin in ECEF coordinates


%% First trajectory

if traj_sel==1 

    %% Trajectory
        
    t_max = 200;                        % Simulation time
    time = (0:ST:(t_max))';             % time vector
    
    pos_NED_N = zeros(t_max/ST+1,1);    % position vector definition (NED coordinates)
    pos_NED_E = zeros(t_max/ST+1,1);
    pos_NED_D = zeros(t_max/ST+1,1);
    
    pos_geodetic = zeros(t_max/ST+1,3);      % wp position in geodetic coordinates
    
    % Define time intervals for each segment in seconds
    t1_end = 30;        % End of the first segment at 30 seconds
    t2_end = 80;        % End of the second segment at 80 seconds
    t3_end = 130;       % End of the third segment at 130 seconds
    t4_end = 180;       % End of the fourth segment at 180 seconds
    t5_end = t_max;     % End of the fifth segment at 200 seconds
    
    % Define constants for the trajectory
    d4_speed = 0.5;                                             % Down speed third and fourth segment [m/s]
    n1_acc = 0.03;                                              % North acceleration first segment [m/s^2]
    e3_acc = 0.04;                                              % east acceleration third segment [m/s^2]
    w2 = pi/2/(t2_end-t1_end);                                  % angular spedd segments second and third[rad/s]
    w4 = 3*pi/2/(t3_end-t4_end);                                % angular speed segments four and five[rad/s]
    n2_amp = 2*n1_acc*t1_end/w2;                                % sin amplitude north second segment [m]
    e2_amp = 20;                                                % sin amplitude east second segment [m]
    amp4 = (e2_amp*w2 + 2*e3_acc*(t3_end-t2_end))/w4;           % sin amplitude fourth segment [m]
    
    % Initialize positions
    n_start = 0;
    e_start = 0;
    d_start = 0;
    
    % Calculate positions for each segment
    for i = 1:length(time)
        t = time(i);
        if t <= t1_end
            % First segment: Accelerated movement in the North direction
            pos_NED_N(i) = n_start + n1_acc * t^2;  
            pos_NED_E(i) = e_start;
            pos_NED_D(i) = d_start;
        elseif t <= t2_end
            % Second segment: Elliptical motion in North-east plane
            pos_NED_N(i) = pos_NED_N(t1_end/ST) + n2_amp * cos(w2 * (t - t1_end) - pi/2);
            pos_NED_E(i) = pos_NED_E(t1_end/ST) - e2_amp * (sin(w2 * (t - t1_end) - pi/2) + 1);
            pos_NED_D(i) = pos_NED_D(t1_end/ST); 
        elseif t <= t3_end
            % Third segment: Accelerated movement in east-down plane
            pos_NED_N(i) = pos_NED_N(t2_end/ST); 
            pos_NED_E(i) = pos_NED_E(t2_end/ST) - e2_amp * w2 * (t - t2_end) - e3_acc * (t - t2_end)^2; 
            pos_NED_D(i) = pos_NED_D(t2_end/ST) - d4_speed * (t - t2_end); 
        elseif t <= t4_end
            % Fourth segment: Spiral downward movement
            pos_NED_N(i) = pos_NED_N(t3_end/ST) - amp4 * (cos(w4 * (t - t3_end)) - 1);
            pos_NED_E(i) = pos_NED_E(t3_end/ST) - amp4 * sin(w4 * (t - t3_end));
            pos_NED_D(i) = pos_NED_D(t3_end/ST) + d4_speed * (t - t3_end);
        else
            % Fifth segment: Acelerated movement in the Nord-East plane
            pos_NED_N(i) = pos_NED_N(t4_end/ST) + amp4 * w4 * (t - t4_end); 
            pos_NED_E(i) = pos_NED_E(t4_end/ST) - amp4 * w4^2 * (t - t4_end)^2;
            pos_NED_D(i) = pos_NED_D(t4_end/ST); 
        end
    end
                        
    pos_NED = [pos_NED_N pos_NED_E pos_NED_D];  % wp position in NED
    
    
    %% Conversion of the trajectory from NED to ECEF and from ECEF to GEOD
    
    for i = 1 : length(pos_NED)
    
        %  NED to ECEF 
        pos_ECEF = Rot_ned2ecef(pos_NED(i,:), ECEF0, NED0_lat, NED0_lon);
        
        % ECEF to GEOD
        pos_geodetic(i,:) = Rot_ecef2geod(pos_ECEF);
        
    end
    
    
    %% Calculation of vel and acc
    

    % Velocities calculation
    vel_NED_N = [0; diff(pos_NED_N)/ST];
    vel_NED_E = [0; diff(pos_NED_E)/ST];
    vel_NED_D = [0; diff(pos_NED_D)/ST];
    vel_NED =   [vel_NED_N vel_NED_E vel_NED_D];
    
    % acceleration calculation
    acc_NED_N = [0; diff(vel_NED_N)/ST];
    acc_NED_E = [0; diff(vel_NED_E)/ST];
    acc_NED_D = [0; diff(vel_NED_D)/ST];
    acc_NED = [acc_NED_N acc_NED_E acc_NED_D];
    
    
    %% Calculation of orientation in Euler angles (ZYX) and conversion in quaternion
    
    psi_wp = zeros(length(vel_NED_D),1); 
    theta_wp = zeros(length(vel_NED_D),1);
    phi_wp = zeros(length(vel_NED_D),1);
    
    g = 9.81;  % gravitational acceleration [m/s^2]
    
    for i = 1 : length(vel_NED_D)
        psi_wp(i) = unwrap(atan2(vel_NED_E(i,1), vel_NED_N(i,1)));    
        theta_wp(i) = unwrap(atan2(-vel_NED_D(i,1), sqrt(vel_NED_N(i,1)^2 + vel_NED_E(i,1)^2))); 
        phi_wp(i) = unwrap(atan2(acc_NED_E(i,1), acc_NED_D(i,1) + g));
    end
    
    % Conversion of angles from radians to degrees
    euler_angles = rad2deg([psi_wp theta_wp phi_wp]);               % [yaw, pitch, roll]
    quat_wp = eul2quat([psi_wp theta_wp phi_wp],'ZYX');             % orientation quaternion
    
    
    %% Waypoints generation
    
    % number of waypoints
    n_wp = 45;
    idx = round(linspace(1, length(time), n_wp));

    % wp: Time [s], Position (x,y,z) [m], Orientation (yaw pitch roll) [DEG]
    waypoints_ned = [time(idx), pos_NED(idx, :), euler_angles(idx, :)];
    waypoints_geod = [time(idx), pos_geodetic(idx, :), euler_angles(idx, :)];
    
    waypoints_geod = [waypoints_geod(1,:);
                      0.5 waypoints_geod(1,2:7);
                      waypoints_geod(2:n_wp,:)];  % in order to have v(0)=0 and a(0)=0
 

    %% Plot

    % Traiettoria, in NED, per mostrare il suo andamento in un sistema cartesiano
    figure;
    plot3(pos_NED_N(:,1), pos_NED_E(:,1), pos_NED_D(:,1), "b" );
    hold on;
    plot3(waypoints_ned(:,2), waypoints_ned(:,3), waypoints_ned(:,4), 'ko');
    title("Trajectory with Waypoints")
    xlabel("North")
    ylabel("East")
    zlabel("Down")
    grid on
    axis equal
    set(gca,"XDir","reverse")
    set(gca,"ZDir","reverse")
    
    % Position over time
    figure;
    hold on; grid on;
    plot(time, pos_NED_N(:,1), "b" );
    plot(time, pos_NED_E(:,1), "g" );
    plot(time, pos_NED_D(:,1), "r" );
    title("Position")
    xlabel("Time")
    ylabel("[m]")
    hold off
    legend("North","East","Down")
    
    % Speed over time
    figure;
    hold on; grid on;
    plot(time, vel_NED_N(:,1), "b" );
    plot(time, vel_NED_E(:,1), "g" );
    plot(time, vel_NED_D(:,1), "r" );
    title("Velocity")
    xlabel("Time")
    ylabel("[m/s]")
    legend("V_n","V_e","V_d")
    hold off
    
    % Acceleration over time
    figure;
    hold on; grid on;
    plot(time, acc_NED_N(:,1), "b" );
    plot(time, acc_NED_E(:,1), "g" );
    plot(time, acc_NED_D(:,1), "r" );
    title("Acceleration in Navigation Frame, fixed at initial point")
    xlabel("Time")
    ylabel("[m/s^2]")
    legend("a_n","a_e","a_d")
    hold off
    

%% Second trajectory

elseif traj_sel==2

    waypoints_ned = [ 0   0   0         0         0         0         0;...        
        1   0           0         0         0         0         0;...
    6.9444   27.0353  -11.0895    -1.2691  -17.8689    4.6448    4.4314;...
   13.8889   38.0952  -25.0973    -2.4873  -51.7070   -1.8029   -1.8645;...
   20.8333   46.6974  -48.0545    -3.6128  -69.4588   -6.6726   -6.1263;...
   27.7778   39.6313  -71.0117    -4.7212 -107.1080  -10.8735   -9.1531;...
   34.7222   27.9570  -79.9611    -5.9627 -142.5267  -13.1720   -8.7144;...
   41.6667  -44.5469  -82.2957    -6.4027 -178.1557   -8.0442   -2.0766;...
   48.6111  -67.5883  -74.9027    -7.0973  162.2108   -6.5044    3.2926;...
   55.5556  -81.7204  -50.3891    -8.6248  119.9635   -8.1054    3.0096;...
   62.5000  -86.3287   -3.3074   -10.7885   95.5902   -7.6819   -1.3601;...
   69.4444  -85.4071   47.2763   -13.3720   88.9562   -3.7470   -6.6140;...
   76.3889  -69.7389   76.4591   -15.2714   61.7688    1.5208  -12.3492;...
   83.3333  -46.3902   86.9650   -15.9091   24.2255    9.3477  -13.2543;...
   90.2778  -19.3548   89.2996   -15.7643    4.9355   14.8030   -8.1259;...
   97.2222    2.1505   88.9105   -14.7595   -1.0366   14.6919   -6.5567;...
  104.1667    8.6022   88.9105   -13.5347         0   11.9302   -7.4452;...
  111.1111   12.2888   86.9650   -13.3567  -27.8217    3.0853   -7.7571;...
  118.0556   14.1321   85.4086   -13.6538  -40.1763   -8.4237   -8.6308;...
  125.0000   15.0538   83.0739   -13.8232  -68.4570  -13.3703   -4.1111;...
  131.9444   14.1321   78.7938   -14.4416 -102.1521  -12.4273    4.4139;...
  138.8889    7.6805   78.4047   -14.8874 -176.5486   -8.7867    9.2389;...
  145.8333   -0.9217   76.4591   -14.2209 -167.2560   -0.4272    9.7053;...
  152.7778   -1.5361   70.2335   -13.3239  -95.6365    5.8486    6.1606;...
  159.7222    0.3072   64.3969   -12.2226  -72.4727    6.2868   -0.1808;...
  166.6667    6.7588   62.4514   -11.1399  -16.7810    8.5828   -0.7664;...
  173.6111   11.0599   60.1167   -10.8808  -28.4932   12.3066    4.7437;...
  180.5556   15.9754   55.4475   -10.5200  -43.5283   12.0021    8.3825;...
  187.5000   16.8971   49.2218    -9.3512  -81.5790    6.3497    7.3499;...
  194.4444   15.0538   42.6070    -7.4707 -105.5714   -0.8404    1.7566;...
  201.3889   14.1321   35.2140    -5.0758  -97.1062   -6.5643   -2.5193;...
  208.3333   11.0599   29.3774    -2.7465 -117.7610   -9.9435   -0.2147;...
  215.2778    8.6022   25.8755    -1.8824 -125.0622  -11.0863    2.4769;...
  222.2222    6.7588   20.8171    -2.2549 -110.0222  -11.5590    4.6307;...
  229.1667    2.1505   11.8677    -1.6681 -117.2452   -8.1527    5.6081;...
  236.1111    0.3072    5.6420    -0.5689 -106.4931   -2.8508    3.2170;...
  243.0556    0.3072    4.8638   -0.9765  -90.0000    4.6519   -1.9190;...
  250.0000   -0.6144    1.7510    0.000   -106.4931   14.8082   -9.5876];
  
    pos2_geodetic = zeros(length(waypoints_ned(:,1)),3);

    % conversion in geodetic coordinates 
    for i = 1 : length(waypoints_ned(:,1))
        pos_ecef2 = Rot_ned2ecef(waypoints_ned(i,2:4), ECEF0, NED0_lat, NED0_lon);
        pos2_geodetic(i,:) = Rot_ecef2geod(pos_ecef2);
    end

    waypoints_geod = [waypoints_ned(:,1), pos2_geodetic(:,1:3),waypoints_ned(:,4:7)];


    %% Plot
    
    % Traiettoria, in NED, per mostrare il suo andamento in un sistema cartesiano
    figure;
    plot3(waypoints_ned(:,2), waypoints_ned(:,3), waypoints_ned(:,4), 'ko');
    title("Waypoints")
    xlabel("North")
    ylabel("East")
    zlabel("Down")
    grid on
    axis equal
    set(gca,"XDir","reverse")
    set(gca,"ZDir","reverse")

end
