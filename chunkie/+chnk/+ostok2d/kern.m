function varargout = kern(k, srcinfo, targinfo, type, varargin)
%CHNK.OSTOK2D.KERN   Evaluate the oscillatory Stokes kernel.
%
% Oscillatory Stokes: -Lap u - k^2 u + grad p = 0, div u = 0 (viscosity 1),
% stress sigma = -p I + grad u + grad u^T, traction sigma n.
%
% type 'svel'    single layer (Stokeslet), 2x2
% type 'spres'   pressure of the single layer, 1x2
% type 'strac'   traction of the single layer (normal at the target), 2x2;
%                the adjoint of 'dvel'
% type 'dvel'    double layer (normal at the source), 2x2
% type 'dpres'   pressure of the double layer, 1x2
% type 'dtrac'   traction of the double layer (normal at the target), 2x2
% type 'c'       combined field coefs(1)*D + coefs(2)*S, 2x2
% type 'cpres'   pressure of the combined field, 1x2
% type 'ctrac'   traction of the combined field, 2x2
% type 'src'     velocity of a point source (div u = delta_y), 2x1
% type 'srcpres' pressure of the point source, 1x1
% type 'srctrac' traction of the point source (normal at the target), 2x1
%
% The kernels are derivatives of G = i/4 H0(k r) + log(r)/(2 pi), from
% chnk.flex2d.helmdiffgreen, with d = targ - src.

src = srcinfo.r(:,:);
targ = targinfo.r(:,:);
rx = targ(1,:).' - src(1,:);
ry = targ(2,:).' - src(2,:);
r2 = rx.^2 + ry.^2;
[Nt, Ns] = size(rx);

switch lower(type)

    case {'svel', 's', 'single'}

        [~,~,hess] = chnk.flex2d.helmdiffgreen(k,src,targ);
        hess = hess/(k*k);
        Kxx = -hess(:,:,3);
        Kxy = hess(:,:,2);
        Kyy = -hess(:,:,1);

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, 2*Ns);
            K(1:2:end, 1:2:end) = Kxx;
            K(1:2:end, 2:2:end) = Kxy;
            K(2:2:end, 1:2:end) = Kxy;
            K(2:2:end, 2:2:end) = Kyy;
            varargout = {K};
        else
            varargout = {Kxx, Kxy, Kyy};
        end

    case 'spres'

        % P_j = d_j/(2 pi r^2), independent of k
        Kx = 1/(2*pi) * rx ./ r2;
        Ky = 1/(2*pi) * ry ./ r2;

        if ( nargout == 1 )
            % Interleave
            K = zeros(Nt, 2*Ns);
            K(:,1:2:end) = Kx;
            K(:,2:2:end) = Ky;
            varargout = {K};
        else
            varargout = {Kx, Ky};
        end

    case 'strac'

        [~,~,~,der3] = chnk.flex2d.helmdiffgreen(k,src,targ);
        der3 = der3/(k*k);
        [~,grad] = chnk.lap2d.green(src,targ);

        % normal at the target
        nx = repmat(targinfo.n(1,:).',1,Ns);
        ny = repmat(targinfo.n(2,:).',1,Ns);

        % strac(x,y) = dvel(y,x)^T; the double layer block is odd in x-y,
        % so this is minus the double layer block with the target normal
        Kxx = (grad(:,:,1) - 2*der3(:,:,3)).*nx ...
            + (der3(:,:,2) - der3(:,:,4)).*ny;
        Kxy = (grad(:,:,2) + 2*der3(:,:,2)).*nx ...
            + (der3(:,:,3) - der3(:,:,1)).*ny;
        Kyx = (der3(:,:,2) - der3(:,:,4)).*nx ...
            + (grad(:,:,1) + 2*der3(:,:,3)).*ny;
        Kyy = (der3(:,:,3) - der3(:,:,1)).*nx ...
            + (grad(:,:,2) - 2*der3(:,:,2)).*ny;

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, 2*Ns);
            K(1:2:end, 1:2:end) = Kxx;
            K(1:2:end, 2:2:end) = Kxy;
            K(2:2:end, 1:2:end) = Kyx;
            K(2:2:end, 2:2:end) = Kyy;
            varargout = {K};
        else
            varargout = {Kxx, Kyx, Kxy, Kyy};
        end

    case {'dvel', 'd', 'double'}

        [~,~,~,der3] = chnk.flex2d.helmdiffgreen(k,src,targ);
        der3 = der3/(k*k);
        [~,grad] = chnk.lap2d.green(src,targ);

        % normal at the source
        nx = repmat(srcinfo.n(1,:),Nt,1);
        ny = repmat(srcinfo.n(2,:),Nt,1);

        Kxx = -((grad(:,:,1) - 2*der3(:,:,3)).*nx ...
              + (der3(:,:,2) - der3(:,:,4)).*ny);
        Kxy = -((grad(:,:,2) + 2*der3(:,:,2)).*nx ...
              + (der3(:,:,3) - der3(:,:,1)).*ny);
        Kyx = -((der3(:,:,2) - der3(:,:,4)).*nx ...
              + (grad(:,:,1) + 2*der3(:,:,3)).*ny);
        Kyy = -((der3(:,:,3) - der3(:,:,1)).*nx ...
              + (grad(:,:,2) - 2*der3(:,:,2)).*ny);

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, 2*Ns);
            K(1:2:end, 1:2:end) = Kxx;
            K(1:2:end, 2:2:end) = Kyx;
            K(2:2:end, 1:2:end) = Kxy;
            K(2:2:end, 2:2:end) = Kyy;
            varargout = {K};
        else
            varargout = {Kxx, Kxy, Kyx, Kyy};
        end

    case 'dpres'

        % pi_j = -k^2 Phi_0 n_j(y) - 2 sum_l d_l P_j n_l(y),
        % Phi_0 = -log(r)/(2 pi), P_j = pressure of the Stokeslet
        [phi0, ~, hl] = chnk.lap2d.green(src,targ);
        nx = repmat(srcinfo.n(1,:),Nt,1);
        ny = repmat(srcinfo.n(2,:),Nt,1);

        Kx = -k*k*phi0.*nx + 2*(hl(:,:,1).*nx + hl(:,:,2).*ny);
        Ky = -k*k*phi0.*ny + 2*(hl(:,:,2).*nx + hl(:,:,3).*ny);

        if ( nargout == 1 )
            % Interleave
            K = zeros(Nt, 2*Ns);
            K(:,1:2:end) = Kx;
            K(:,2:2:end) = Ky;
            varargout = {K};
        else
            varargout = {Kx, Ky};
        end

    case 'dtrac'

        % T_ij = -pi_j n_i(x) + sum_m (d_m D_ij + d_i D_mj) n_m(x), with
        % D_ij = -sum_l (-P_i delta_jl + d_l S_ji + d_j S_li) n_l(y)
        [px, py] = chnk.ostok2d.kern(k, srcinfo, targinfo, 'dpres');
        pi_j = {px, py};

        [~,~,hl] = chnk.lap2d.green(src,targ);
        dP = {-hl(:,:,1), -hl(:,:,2); -hl(:,:,2), -hl(:,:,3)};  % dP{j,l} = d_l P_j

        [~,~,~,~,der4] = chnk.flex2d.helmdiffgreen(k,src,targ);
        der4 = der4/(k*k);
        H4 = @(i,j,l,m) der4(:,:,i+j+l+m-3);
        dd = @(i,j) double(i==j);

        nsrc = {repmat(srcinfo.n(1,:),Nt,1), repmat(srcinfo.n(2,:),Nt,1)};
        ntarg = {repmat(targinfo.n(1,:).',1,Ns), repmat(targinfo.n(2,:).',1,Ns)};

        % ddS{i,j,l,m} = d_m d_l S_ij
        ddS = cell(2,2,2,2);
        for i = 1:2
        for j = 1:2
        for l = 1:2
        for m = 1:2
            ddS{i,j,l,m} = H4(i,j,l,m) - dd(i,j)*(H4(1,1,l,m) + H4(2,2,l,m));
        end
        end
        end
        end

        % dD{i,j,m} = d_m D_ij
        dD = cell(2,2,2);
        for i = 1:2
        for j = 1:2
        for m = 1:2
            acc = zeros(Nt,Ns);
            for l = 1:2
                acc = acc + (-dP{i,m}*dd(j,l) + ddS{j,i,l,m} + ddS{l,i,j,m}).*nsrc{l};
            end
            dD{i,j,m} = -acc;
        end
        end
        end

        T = cell(2,2);
        for i = 1:2
        for j = 1:2
            T{i,j} = -pi_j{j}.*ntarg{i};
            for m = 1:2
                T{i,j} = T{i,j} + (dD{i,j,m} + dD{m,j,i}).*ntarg{m};
            end
        end
        end

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, 2*Ns);
            K(1:2:end, 1:2:end) = T{1,1};
            K(1:2:end, 2:2:end) = T{1,2};
            K(2:2:end, 1:2:end) = T{2,1};
            K(2:2:end, 2:2:end) = T{2,2};
            varargout = {K};
        else
            varargout = {T{1,1}, T{2,1}, T{1,2}, T{2,2}};
        end

    case {'c', 'combined'}

        coefs = varargin{1};
        [Sxx, Sxy, Syy] = chnk.ostok2d.kern(k, srcinfo, targinfo, 's');
        [Dxx, Dxy, Dyx, Dyy] = chnk.ostok2d.kern(k, srcinfo, targinfo, 'd');
        Kxx = coefs(1)*Dxx + coefs(2)*Sxx;
        Kyy = coefs(1)*Dyy + coefs(2)*Syy;
        Kxy = coefs(1)*Dxy + coefs(2)*Sxy;
        Kyx = coefs(1)*Dyx + coefs(2)*Sxy;

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, 2*Ns);
            K(1:2:end, 1:2:end) = Kxx;
            K(1:2:end, 2:2:end) = Kyx;
            K(2:2:end, 1:2:end) = Kxy;
            K(2:2:end, 2:2:end) = Kyy;
            varargout = {K};
        else
            varargout = {Kxx, Kxy, Kyx, Kyy};
        end

    case 'cpres'

        coefs = varargin{1};
        [Sx, Sy] = chnk.ostok2d.kern(k, srcinfo, targinfo, 'spres');
        [Dx, Dy] = chnk.ostok2d.kern(k, srcinfo, targinfo, 'dpres');
        Kx = coefs(1)*Dx + coefs(2)*Sx;
        Ky = coefs(1)*Dy + coefs(2)*Sy;

        if ( nargout == 1 )
            % Interleave
            K = zeros(Nt, 2*Ns);
            K(:,1:2:end) = Kx;
            K(:,2:2:end) = Ky;
            varargout = {K};
        else
            varargout = {Kx, Ky};
        end

    case 'ctrac'

        coefs = varargin{1};
        [Sxx, Syx, Sxy, Syy] = chnk.ostok2d.kern(k, srcinfo, targinfo, 'strac');
        [Dxx, Dyx, Dxy, Dyy] = chnk.ostok2d.kern(k, srcinfo, targinfo, 'dtrac');
        Kxx = coefs(1)*Dxx + coefs(2)*Sxx;
        Kyx = coefs(1)*Dyx + coefs(2)*Syx;
        Kxy = coefs(1)*Dxy + coefs(2)*Sxy;
        Kyy = coefs(1)*Dyy + coefs(2)*Syy;

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, 2*Ns);
            K(1:2:end, 1:2:end) = Kxx;
            K(1:2:end, 2:2:end) = Kxy;
            K(2:2:end, 1:2:end) = Kyx;
            K(2:2:end, 2:2:end) = Kyy;
            varargout = {K};
        else
            varargout = {Kxx, Kyx, Kxy, Kyy};
        end

    case 'src'

        % u = grad phi, phi = log(r)/(2 pi), independent of k
        Kx = rx ./ (2*pi*r2);
        Ky = ry ./ (2*pi*r2);

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, Ns);
            K(1:2:end,:) = Kx;
            K(2:2:end,:) = Ky;
            varargout = {K};
        else
            varargout = {Kx, Ky};
        end

    case 'srcpres'

        % p = k^2 phi = k^2 log(r)/(2 pi)
        K = k*k*log(r2)/(4*pi);
        varargout = {K};

    case 'srctrac'

        % sigma = -p I + 2 Hess(phi),
        % Hess(phi)_il = (delta_il r^2 - 2 d_i d_l)/(2 pi r^4)
        p = chnk.ostok2d.kern(k, srcinfo, targinfo, 'srcpres');
        nx = repmat(targinfo.n(1,:).',1,Ns);
        ny = repmat(targinfo.n(2,:).',1,Ns);
        dn = rx.*nx + ry.*ny;
        Kx = -p.*nx + (nx.*r2 - 2*rx.*dn)./(pi*r2.^2);
        Ky = -p.*ny + (ny.*r2 - 2*ry.*dn)./(pi*r2.^2);

        if ( nargout == 1 )
            % Interleave
            K = zeros(2*Nt, Ns);
            K(1:2:end,:) = Kx;
            K(2:2:end,:) = Ky;
            varargout = {K};
        else
            varargout = {Kx, Ky};
        end

    otherwise
        error('Unknown oscillatory Stokes kernel type ''%s''.', type);

end

end
