function [cube, Nx, Ny, Nt, dx, dy, dt] = load_ins(filename)
    fid = fopen(filename,'r');
    if fid == -1
        error('Could not open file: %s (check path/working directory)', filename);
    end

    h1 = fgetl(fid);  % "Nx Ny Nt"
    dims = sscanf(h1, '%d %d %d');
    if numel(dims) ~= 3, error('Bad header line 1 in %s: %s', filename, h1); end
    Nx = dims(1); Ny = dims(2); Nt = dims(3);

    h2 = fgetl(fid);  % "dx dy dt"
    steps = sscanf(h2, '%e %e %e');
    if numel(steps) ~= 3, error('Bad header line 2 in %s: %s', filename, h2); end
    dx = steps(1); dy = steps(2); dt = steps(3);

    % --- data
    vals = fscanf(fid, '%f');
    fclose(fid);

    need = Nx*Ny*Nt;
    if numel(vals) < need
        error('File %s has only %d values, expected %d', filename, numel(vals), need);
    end
    vals = vals(1:need);

    % File order is x-fastest, then y, then time slices
    cube = reshape(vals, [Nx, Ny, Nt]);   % (x, y, t)
    cube = permute(cube, [2, 1, 3]);        % -> (y, x, t) for imagesc
end
