function obj = ostok2d(type, zk, coefs)
%KERNEL.OSTOK2D   Construct the oscillatory Stokes kernel.
% KERNEL.OSTOK2D('svel', zk)
%   constructs the single-layer Oscillatory Stokes kernel for velocity with
%   wavenumber zk. KERNEL.OSTOK2D('s', zk) and KERNEL.OSTOK2D('single', zk)
%   are equivalent.
% KERNEL.OSTOK2D('dvel', zk)
%   constructs the Double-layer Oscillatory Stokes kernel for velocity with
%   wavenumber zk. KERNEL.OSTOK2D('d', zk) and KERNEL.OSTOK2D('double', zk)
%   are equivalent.
% KERNEL.OSTOK2D('cvel', zk, coefs)
%   constructs the Combined field Oscillatory Stokes kernel for velocity
%   with wavenumber zk and coefs, i.e. coefs(1)*D + coefs(2)*S. If coefs
%   is not given, it defaults to [1 1]. KERNEL.OSTOK2D('c', zk, coefs) and
%   KERNEL.OSTOK2D('combined', zk, coefs) are equivalent.
% KERNEL.OSTOK2D('cpres', zk, coefs), KERNEL.OSTOK2D('ctrac', zk, coefs)
%   construct the pressure and traction of the combined field
%   coefs(1)*D + coefs(2)*S. If coefs is not given, it defaults to [1 1].
% KERNEL.OSTOK2D('strac', zk)
%   constructs the single-layer Oscillatory Stokes kernel for traction
%   (normal at the target), the adjoint of the double layer.
% KERNEL.OSTOK2D('spres', zk), KERNEL.OSTOK2D('dpres', zk)
%   construct the single- and double-layer Oscillatory Stokes kernels for
%   pressure.
% KERNEL.OSTOK2D('dtrac', zk)
%   constructs the double-layer Oscillatory Stokes kernel for traction
%   (normal at the target). It is hypersingular on the boundary.
% KERNEL.OSTOK2D('src', zk), KERNEL.OSTOK2D('srcpres', zk),
% KERNEL.OSTOK2D('srctrac', zk)
%   construct the velocity, pressure and traction of a point source
%   (div u = delta) with a scalar density.
%
% See also CHNK.OSTOK2D.KERN.

% author: Kshitij Sinha

if ( nargin < 1 )
    error('Missing Oscillatory Stokes kernel type.');
end

if ( nargin < 2 )
    error('Missing Oscillatory Stokes wave number k.');
end

obj = kernel();
obj.name = 'ostokes';
obj.params.zk = zk;

switch lower(type)
    case {'svel', 'svelocity', 's', 'single'}
        obj.type = 'svel';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 's');
        obj.fmm = [];
        obj.opdims = [2, 2];
        obj.sing = 'log';
    case {'dvel', 'dvelocity', 'd', 'double'}
        obj.type = 'dvel';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'd');
        obj.fmm = [];
        obj.opdims = [2, 2];
        obj.sing = 'log';
    case {'cvel', 'cvelocity', 'c', 'combined'}
        if ( nargin < 3 )
            warning(['Missing combined layer parameter coefs. ' ...
                'Defaulting to [1 1].']);
            coefs = ones(2,1);
        end
        obj.type = 'cvel';
        obj.params.coefs = coefs;
        obj.eval = @(s,t) coefs(1)*chnk.ostok2d.kern(zk, s, t, 'd') + ...
                          coefs(2)*chnk.ostok2d.kern(zk, s, t, 's');
        obj.fmm = [];
        obj.opdims = [2, 2];
        obj.sing = 'log';
    case {'cpres', 'cpressure'}
        if ( nargin < 3 )
            warning(['Missing combined layer parameter coefs. ' ...
                'Defaulting to [1 1].']);
            coefs = ones(2,1);
        end
        obj.type = 'cpres';
        obj.params.coefs = coefs;
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'cpres', coefs);
        obj.fmm = [];
        obj.opdims = [1, 2];
        obj.sing = 'hs';
    case {'ctrac', 'ctraction'}
        if ( nargin < 3 )
            warning(['Missing combined layer parameter coefs. ' ...
                'Defaulting to [1 1].']);
            coefs = ones(2,1);
        end
        obj.type = 'ctrac';
        obj.params.coefs = coefs;
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'ctrac', coefs);
        obj.fmm = [];
        obj.opdims = [2, 2];
        obj.sing = 'hs';
    case {'strac', 'straction'}
        obj.type = 'strac';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'strac');
        obj.fmm = [];
        obj.opdims = [2, 2];
        obj.sing = 'log';
    case {'spres', 'spressure'}
        obj.type = 'spres';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'spres');
        obj.fmm = [];
        obj.opdims = [1, 2];
        obj.sing = 'pv';
    case {'dpres', 'dpressure'}
        obj.type = 'dpres';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'dpres');
        obj.fmm = [];
        obj.opdims = [1, 2];
        obj.sing = 'hs';
    case {'dtrac', 'dtraction'}
        obj.type = 'dtrac';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'dtrac');
        obj.fmm = [];
        obj.opdims = [2, 2];
        obj.sing = 'hs';
    case {'src', 'source'}
        obj.type = 'src';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'src');
        obj.fmm = [];
        obj.opdims = [2, 1];
        obj.sing = 'pv';
    case {'srcpres', 'srcpressure'}
        obj.type = 'srcpres';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'srcpres');
        obj.fmm = [];
        obj.opdims = [1, 1];
        obj.sing = 'log';
    case {'srctrac', 'srctraction'}
        obj.type = 'srctrac';
        obj.eval = @(s,t) chnk.ostok2d.kern(zk, s, t, 'srctrac');
        obj.fmm = [];
        obj.opdims = [2, 1];
        obj.sing = 'hs';
    otherwise
        error('Unknown Oscillatory Stokes kernel type ''%s''.', type);
end

icheck = exist(['fmm2d.' mexext], 'file');
if icheck ~=3
    obj.fmm = [];
end

end
