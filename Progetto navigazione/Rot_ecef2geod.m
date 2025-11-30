function geod = Rot_ecef2geod(ecef)

    % Conversion from ECEF frame to geodetic coordinates
        
    global re rp e2 ep2 
    
    X = ecef(1);
    Y = ecef(2);
    Z = ecef(3);
    
    % longitude [°]
    lon = atan2(Y, X); 
    
    r = sqrt(X^2 + Y^2);
    theta = atan2(Z*re, r*rp);
    
    % latitude [°]
    lat = atan2(Z + ep2*rp*(sin(theta))^3, r - e2*re*(cos(theta))^3);   
    
    % Normal radius radius
    N = re/sqrt(1 - e2*sin(lat)^2);  
    
    % altitude [m]
    h = r/cos(lat) - N; 
    
    lat = rad2deg(lat);
    lon = rad2deg(lon);
    
    
    geod = [lat, lon, h];

end
