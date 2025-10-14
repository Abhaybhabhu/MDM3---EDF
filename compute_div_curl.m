function [div2D, curl2D] = compute_div_curl(ux, uy, dx, dy)
% COMPUTE_DIV_CURL - central-difference divergence & scalar curl (2D P–SV)
% INPUTS:
%   ux, uy : Ny-by-Nx displacement components (same time slice)
%   dx, dy : spatial steps (meters)
% OUTPUTS:
%   div2D  : (Ny-2)-by-(Nx-2)   interior region only
%   curl2D : (Ny-2)-by-(Nx-2)   interior region only
%
% Notes:
% - Uses central differences; trims 1 cell on each edge (valid interior).
% - This matches why vendor curl/div are smaller (no boundaries).

    % central differences along x
    dux_dx = (ux(:,3:end) - ux(:,1:end-2)) / (2*dx);
    duy_dx = (uy(:,3:end) - uy(:,1:end-2)) / (2*dx);

    % central differences along y
    dux_dy = (ux(3:end,:) - ux(1:end-2,:)) / (2*dy);
    duy_dy = (uy(3:end,:) - uy(1:end-2,:)) / (2*dy);

    % align shapes to the interior region (trim once more to match)
    % after the diffs:
    %   dux_dx, duy_dx are Ny x (Nx-2)
    %   dux_dy, duy_dy are (Ny-2) x Nx
    % we want (Ny-2) x (Nx-2)
    dux_dx = dux_dx(2:end-1, :);
    duy_dx = duy_dx(2:end-1, :);
    dux_dy = dux_dy(:, 2:end-1);
    duy_dy = duy_dy(:, 2:end-1);

    % divergence & (out-of-plane) curl_z
    div2D  = dux_dx + duy_dy;          % ∂ux/∂x + ∂uy/∂y
    curl2D = duy_dx - dux_dy;          % ∂uy/∂x - ∂ux/∂y
end
