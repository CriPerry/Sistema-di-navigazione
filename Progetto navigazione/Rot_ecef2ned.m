function ned = Rot_ecef2ned(ecef, origin_ecef, origin_ned_lat, origin_ned_lon)

    % Rotation from ECEF coordinates to NED coordinates 

    % NED frame origin in geodetic coordinates
    phi = deg2rad(origin_ned_lat); 
    lambda = deg2rad(origin_ned_lon);

    % rotation matrix from ECEF to NED
    T_ecef2ned = [-sin(phi)*cos(lambda) -sin(phi)*sin(lambda) cos(phi);  
                  -sin(lambda)           cos(lambda)             0;
                  -cos(phi)*cos(lambda) -cos(phi)*sin(lambda) -sin(phi)];                                           
    
    % displacement in ecef coordinates
    d_ecef = ecef' - origin_ecef';      % in ECEF coordinates, ---> origin_ecef = NED System origin in ECEF coordinates
                                        % d_ecef is the vector point-origin_ned in ecef coordinates 
    
    % transform displacement in ned coordinates                                    
    ned = T_ecef2ned * d_ecef;          
    ned = ned';
    
end
