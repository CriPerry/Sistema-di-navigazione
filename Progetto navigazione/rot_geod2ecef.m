function ecef =rot_geod2ecef(geod)
    
    % Transformation from geodetic coordinates [°, °, m] to ECEF coordinates [m; m; m]
     
    global re e2  

    lat = deg2rad(geod(1));
    lon = deg2rad(geod(2));
    alt = geod(3);

    % Normal Radius
    N = re/sqrt(1 - e2*(sin(lat))^2);  

    % ECEF coordinates x, y, z
    X = (N + alt)*cos(lat)*cos(lon);
    Y = (N + alt)*cos(lat)*sin(lon);
    Z = ((1 - e2)*N + alt)*sin(lat);
    

    ecef = [X, Y, Z];

    end

