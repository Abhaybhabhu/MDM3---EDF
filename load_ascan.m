function [sig, t, rx_x, rx_y, dt, Nt] = load_ascan(filename)
    fid = fopen(filename,'r');
    assert(fid~=-1, 'Could not open %s', filename);

    % Skip title/comment line (starts with '#')
    first = fgetl(fid); %#ok<NASGU>

    % Header: Nt  dt  rx_x  rx_y
    hdrline = fgetl(fid);
    H = textscan(hdrline, '%f %f %f %f');
    Nt  = H{1};  Nt  = Nt(1);
    dt  = H{2};  dt  = dt(1);
    rx_x = H{3}; rx_x = rx_x(1);   % pixel coords
    rx_y = H{4}; rx_y = rx_y(1);

    % Read Nt samples
    sig = fscanf(fid, '%f', Nt);
    fclose(fid);

    t = (0:Nt-1)' * dt;
end
