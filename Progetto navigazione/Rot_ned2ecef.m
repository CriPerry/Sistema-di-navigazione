function ecef = Rot_ned2ecef(ned, origin_ecef, origin_ned_lat, origin_ned_lon)

    % Conversion from NED frame to ECEF coordinates [m; m; m]

    % NED origin in geodetic coordinates
    phi = deg2rad(origin_ned_lat);
    lambda = deg2rad(origin_ned_lon);

    % rotation matrix from ECEF to NED
    T_ecef2ned = [-sin(phi)*cos(lambda) -sin(phi)*sin(lambda) cos(phi);  
                  -sin(lambda)           cos(lambda)             0;
                  -cos(phi)*cos(lambda) -cos(phi)*sin(lambda) -sin(phi)];
    
    
    ecef = origin_ecef' + T_ecef2ned' * ned';
    
end