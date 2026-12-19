chunkermat_ostok2dTest0();

function chunkermat_ostok2dTest0()

%CHUNKERMAT_OSTOK2DTEST
%
% test the matrix builder and do basic solves for the oscillatory Stokes
% kernels, -Lap u - zk^2 u + grad p = 0, div u = 0:
%   - Dirichlet problem with the combined field; chunkerkerneval against
%     chunkerkernevalmat for the single and double layer velocity,
%     pressure and traction; velocity, pressure and traction in the bulk
%   - interior traction problem with the single layer, 1/2 I + strac
%   - Green's representation S[t] - D[u] for point sources (velocity and
%     pressure)
%   - exterior traction problem with several holes: -1/2 I + strac has one
%     zero singular value per hole (null vector: the normal on that hole),
%     and the augmented integral equation with one point source per hole
%     recovers the field and the flux through each hole

iseed = 8675309;
rng(iseed);

cparams = [];
cparams.eps = 1.0e-10;
cparams.nover = 1;
pref = [];
pref.k = 20;
narms = 3;
amp = 0.25;
start = tic; 
chnkr = chunkerfunc(@(t) starfish(t,narms,amp),cparams,pref);
t1 = toc(start);

fprintf('%5.2e s : time to build geo\n',t1)

% sources

ns = 10;
ts = 0.0+2*pi*rand(ns,1);
sources = starfish(ts,narms,amp);
sources = 3.0*sources;
strengths = randn(2*ns,1);
sources_n = rand(2,ns);

% targets

nt = 100;
ts = 0.0+2*pi*rand(nt,1);
targets = starfish(ts,narms,amp);
targets = targets.*repmat(rand(1,nt),2,1)*0.8;

plot(chnkr, 'r.'); hold on;
plot(targets(1,:), targets(2,:), 'kx')
plot(sources(1,:), sources(2,:), 'bo')
axis equal

zk = 2.3;
kerns = kernel('ostok', 'd', zk);

% eval u on bdry

targs = chnkr.r; 
targs = reshape(targs,2,chnkr.k*chnkr.nch);

srcinfo = []; 
srcinfo.r = sources;
srcinfo.n = sources_n;
targinfo = []; 
targinfo.r = targs; 
targinfo.n = chnkr.n(:,:);
kernmats = kerns.eval(srcinfo,targinfo);
ubdry = kernmats*strengths;

% eval u at targets

targinfo = []; 
targinfo.r = targets;
targets_n = rand(2, nt);
targets_n = targets_n./sqrt(targets_n(1,:).^2+targets_n(2,:).^2);
targinfo.n = targets_n;
kernmatstarg = kerns.eval(srcinfo,targinfo);
utarg = kernmatstarg*strengths;

% solve

% build oscillatory Stokes dirichlet matrix
coefs = [1,1];
fkern = kernel('ostok', 'cvel', zk, coefs);
start = tic; 
D = chunkermat(chnkr,fkern);
t1 = toc(start);

fprintf('%5.2e s : time to assemble matrix\n',t1)

sys = -0.5*eye(size(D,1)) + D;

sys = sys + normonesmat(chnkr)/sum(chnkr.wts(:));

rhs = ubdry; 
rhs = rhs(:);
start = tic; 
sol = gmres(sys,rhs,[],1e-14,100); 
t1 = toc(start);

fprintf('%5.2e s : time for dense gmres\n',t1)

% evaluate at targets and compare

opts.usesmooth=false;
opts.verb=false;
start=tic; 
Dsol = chunkerkerneval(chnkr,fkern,sol,targets,opts);
t1 = toc(start);
fprintf('%5.2e s : time to eval at targs (slow, adaptive routine)\n',t1)

% the oscillatory Stokes kernels have no splitinfo yet, so instead of
% forcepquad the adaptive routine is compared with chunkerkernevalmat

% test oscillatory Stokes SLP velocity
fkerns = kernel('ostok', 'svel', zk);
Ssol = chunkerkerneval(chnkr,fkerns,sol,targets,opts);
Ssys = chunkerkernevalmat(chnkr,fkerns,targets,opts);
err = abs(Ssol - Ssys*sol);
assert(norm(err) < 1e-10);

% test oscillatory Stokes DLP velocity
fkernd = kernel('ostok', 'dvel', zk);
Dsol = chunkerkerneval(chnkr,fkernd,sol,targets,opts);
Dsys = chunkerkernevalmat(chnkr,fkernd,targets,opts);
err = abs(Dsol - Dsys*sol);
assert(norm(err) < 1e-10);

% test oscillatory Stokes SLP traction
fkernstrac = kernel('ostok', 'strac', zk);
Stracsol = chunkerkerneval(chnkr,fkernstrac,sol,targinfo,opts);
Stracsys = chunkerkernevalmat(chnkr,fkernstrac,targinfo,opts);
err = abs(Stracsol - Stracsys*sol);
assert(norm(err) < 1e-10);

% test oscillatory Stokes DLP traction
fkerndtrac = kernel('ostok', 'dtrac', zk);
Dtracsol = chunkerkerneval(chnkr,fkerndtrac,sol,targinfo,opts);
Dtracsys = chunkerkernevalmat(chnkr,fkerndtrac,targinfo,opts);
err = abs(Dtracsol - Dtracsys*sol);
assert(norm(err) < 1e-8);

% test oscillatory Stokes SLP pressure
fkernspres = kernel('ostok', 'spres', zk);
Spressol = chunkerkerneval(chnkr,fkernspres,sol,targinfo,opts);
Spressys = chunkerkernevalmat(chnkr,fkernspres,targinfo,opts);
err = abs(Spressol - Spressys*sol);
assert(norm(err) < 1e-10);

% test oscillatory Stokes DLP pressure
fkerndpres = kernel('ostok', 'dpres', zk);
Dpressol = chunkerkerneval(chnkr,fkerndpres,sol,targinfo,opts);
Dpressys = chunkerkernevalmat(chnkr,fkerndpres,targinfo,opts);
err = abs(Dpressol - Dpressys*sol);
assert(norm(err) < 1e-10);

% velocity in the bulk

Dsol = chunkerkerneval(chnkr,fkern,sol,targets,opts);
relerr = norm(utarg-Dsol,'fro')/(sqrt(chnkr.nch)*norm(utarg,'fro'));
fprintf('relative frobenius error %5.2e\n',relerr);

assert(relerr < 1e-10);

% Test pressure in the bulk (up to a constant c)
fkernp_c = kernel('ostok', 'cpres', zk, coefs);
p = chunkerkerneval(chnkr,fkernp_c,sol,targets,opts);
pex = fkerndpres.eval(srcinfo, targinfo)*strengths;

c = p(1) - pex(1);
relerr = norm(p - c - pex)/norm(pex);
fprintf('pressure: relative error %5.2e\n',relerr);
assert(relerr < 1e-10)

% Test traction in the bulk (the pressure constant c adds -c*n)
fkernt_c = kernel('ostok', 'ctrac', zk, coefs);
t = chunkerkerneval(chnkr,fkernt_c,sol,targinfo,opts);
tex = fkerndtrac.eval(srcinfo, targinfo)*strengths;

t = reshape(t,2,nt) + c*targets_n; 
tex = reshape(tex,2,nt);
relerr = norm(t(:) - tex(:))/norm(tex(:));
fprintf('traction: relative error %5.2e\n',relerr);
assert(relerr < 1e-10)

% Traction problem: data from the double layer traction, single layer
% representation u = S[mu], interior limit 1/2 mu + strac[mu] = t.
% (As zk -> 0 the rigid motions become traction free and this system gets
% ill-conditioned, like 1/zk^2, so zk should not be small here.)

targinfo = []; 
targinfo.r = targs; 
targinfo.n = chnkr.n(:,:);
tbdry = fkerndtrac.eval(srcinfo,targinfo)*strengths;

S = chunkermat(chnkr,fkernstrac);
sys = 0.5*eye(size(S,1)) + S;
sol = gmres(sys,tbdry,[],1e-14,100);

Ssol = chunkerkerneval(chnkr,fkerns,sol,targets,opts);
relerr = norm(utarg-Ssol,'fro')/(sqrt(chnkr.nch)*norm(utarg,'fro'));
fprintf('traction problem: relative frobenius error %5.2e\n',relerr);

assert(relerr < 1e-10);

% Point source: Green's representation S[t] - D[u] = u inside, for the
% velocity u and traction t of point sources outside the domain. Holds for
% pressure too

ssrc = randn(ns,1);
srcinfo = []; 
srcinfo.r = sources;
targinfo = []; 
targinfo.r = targs; 
targinfo.n = chnkr.n(:,:);
usrc = kernel('ostok', 'src', zk).eval(srcinfo,targinfo)*ssrc;
tsrc = kernel('ostok', 'srctrac', zk).eval(srcinfo,targinfo)*ssrc;

targinfo = []; 
targinfo.r = targets;
uex = kernel('ostok', 'src', zk).eval(srcinfo,targinfo)*ssrc;
u = chunkerkerneval(chnkr,fkerns,tsrc,targets,opts) ...
  - chunkerkerneval(chnkr,fkernd,usrc,targets,opts);
relerr = norm(uex-u,'fro')/(sqrt(chnkr.nch)*norm(uex,'fro'));
fprintf('point source: relative frobenius error %5.2e\n',relerr);

assert(relerr < 1e-10);

% and the same for the pressure

pex = kernel('ostok', 'srcpres', zk).eval(srcinfo,targinfo)*ssrc;
p = chunkerkerneval(chnkr,fkernspres,tsrc,targets,opts) ...
  - chunkerkerneval(chnkr,fkerndpres,usrc,targets,opts);
relerr = norm(pex-p)/norm(pex);
fprintf('point source pressure: relative error %5.2e\n',relerr);

assert(relerr < 1e-10);



%% Exterior traction problem, several holes: null space of -1/2 I + strac
%
% Fluid outside nholes holes, boundaries counterclockwise (n points into
% the fluid). With u = S[mu], the traction on the fluid side is
% -1/2 mu + strac[mu].
%
% Let n_j be the normal on hole j (0 on the other holes). The Stokeslet is
% divergence free, so S[n_j] = 0 everywhere (divergence theorem); its
% pressure is -1 inside hole j and 0 outside, so its traction on the fluid
% side is 0 and n_j is a null vector of -1/2 I + strac. Unless zk^2 is a
% Dirichlet eigenvalue of the Stokes operator in one of the holes there are
% no others: exactly nholes zero singular values (about 1e-16, the next
% ones are O(0.1)).
%
% Also, S[mu] is divergence free inside the holes, so it has no flux
% through any hole: traction data with flux (e.g. from point sources in
% the holes) is not in the range. The next section fixes this.

nholes = 3;
ctrs = [randi(100,1,nholes); (randi(100) + rand(1))*(1:nholes)];

start = tic;
chnkr = chunkerfunc(@(t) starfish(t,3,0.25,ctrs(:,1),0,0.5),cparams,pref);
for ii = 2:nholes
    chnkr1 = chunkerfunc(@(t) starfish(t,3,0.5/ii,ctrs(:,ii),0,0.4),cparams,pref);
    chnkr = merge([chnkr, chnkr1]);
end
t1 = toc(start);
fprintf('%5.2e s : time to build geo\n',t1);


figure
plot(chnkr, 'k.'); 
axis equal

title(sprintf('%d holes', nholes));

% single layer traction kernel definition

fkern = kernel('ostok', 'strac', zk);
start = tic; 
D = chunkermat(chnkr,fkern);
t1 = toc(start);

fprintf('%5.2e s : time to assemble matrix\n',t1)

sys = -0.5*eye(size(D,1)) + D;

% SVD

start = tic; 
s = svd(sys);
t1 = toc(start);
fprintf('%5.2e s : time for svd\n',t1)
fprintf('smallest singular values: '); 
fprintf(' %8.1e',s(end:-1:end-nholes-2)); 
fprintf('\n');
nnull = sum(s < 1e-8);
fprintf('number of zero singular values: %d (number of holes %d)\n',nnull,nholes);
assert(nnull == nholes);


%% Exterior traction problem, several holes: augmented integral equation
%
% Same holes as above. Add one point source per hole, at x_j inside hole
% j, with an unknown strength alpha_j:
%
%   u = S[mu] + sum_j alpha_j u_src(x;x_j),
%   alpha_j = (1/|Gamma_j|) int_{Gamma_j} mu.n ds,
%   traction: -1/2 mu + strac[mu] + sum_j alpha_j t_src(x;x_j) = t.
%
% On n_j the first two terms vanish but alpha_j = 1, which leaves
% t_src(x;x_j), not 0: the n_j are no longer null vectors (except at
% isolated zk, e.g. zk^2 = -2/(a^2 log a) for a circular hole of radius
% a < 1 with x_j at its centre). The solve returns alpha_j = the flux of
% the true field through hole j.
%
% Data: traction of point sources (strengths c_j) and Stokeslets in the
% holes. The point sources must not sit at the x_j: there the exact
% solution is mu = sum_j c_j n_j and errors in src and srctrac cancel. The
% Stokeslets have no flux, so S[mu] must produce their whole field; they
% sit at the x_j. Checks:
%   1. the smallest singular value of the augmented matrix is O(1)
%   2. alpha_j = c_j (Stokeslets have no flux)
%   3. u equals the true field in the fluid (the check that sees errors in
%      src and srctrac)

% the holes of the previous section, now with hole(i) = number of the
% hole that boundary point i lies on

start = tic;
chnkr = chunkerfunc(@(t) starfish(t,3,0.25,ctrs(:,1),0,0.5),cparams,pref);
hole = ones(chnkr.npt,1);
for ii = 2:nholes
    chnkr1 = chunkerfunc(@(t) starfish(t,3,0.5/ii,ctrs(:,ii),0,0.4),cparams,pref);
    chnkr = merge([chnkr, chnkr1]);
    hole = [hole; ii*ones(chnkr1.npt,1)];
end
t1 = toc(start);
fprintf('%5.2e s : time to build geo\n',t1);

bdryinfo = [];
bdryinfo.r = chnkr.r(:,:);
bdryinfo.n = chnkr.n(:,:);

% augmented matrix: -1/2 I + strac + Tsrc*W, with alpha = W*mu

fkern = kernel('ostok', 'strac', zk);
start = tic;
D = chunkermat(chnkr,fkern);
t1 = toc(start);
fprintf('%5.2e s : time to assemble matrix\n',t1)

sys = -0.5*eye(size(D,1)) + D;

ww = repmat(chnkr.wts(:).',2,1);                 % weights for (x,y) pairs
W = zeros(nholes,size(D,1));
for j = 1:nholes
    nj = bdryinfo.n.*(hole.' == j);              % n on hole j, 0 elsewhere
    W(j,:) = nj(:).'.*ww(:).'/sum(chnkr.wts(hole == j));
end
xinfo = [];
xinfo.r = ctrs;                                  % x_j: the hole centres
Tsrc = kernel('ostok', 'srctrac', zk).eval(xinfo,bdryinfo);
sysaug = sys + Tsrc*W;

% 1. no zero singular values

s = svd(sysaug);
fprintf('smallest singular value of the augmented matrix: %5.2e\n',s(end));
assert(s(end) > 1e-3);

% data: point sources moved away from the x_j, Stokeslets at the x_j

c = randn(nholes,1);
srcinfo = [];
srcinfo.r = ctrs + 0.12*[1; -0.6];
fsrcinfo = [];
fsrcinfo.r = ctrs;
fstrengths = randn(2*nholes,1);

kernsrc = kernel('ostok', 'src', zk);
kernsrct = kernel('ostok', 'srctrac', zk);
kerns = kernel('ostok', 'svel', zk);

rhs = kernsrct.eval(srcinfo,bdryinfo)*c + fkern.eval(fsrcinfo,bdryinfo)*fstrengths;

% targets in the fluid: 5 around each hole, at distance 1.5 from its
% centre (the holes have radius < 0.65 and the centres are far apart)

ts = 2*pi*rand(1,5*nholes);
targets = repelem(ctrs,1,5) + 1.5*[cos(ts); sin(ts)];

figure
plot(chnkr, 'k.'); hold on;
plot(srcinfo.r(1,:), srcinfo.r(2,:), 'r*')
plot(fsrcinfo.r(1,:), fsrcinfo.r(2,:), 'mo')
plot(targets(1,:), targets(2,:), 'bx')
axis equal
title(sprintf(['%d holes, point sources (red), Stokeslets (magenta), ' ...
    'targets (blue)'], nholes));

targinfo = [];
targinfo.r = targets;
uex = kernsrc.eval(srcinfo,targinfo)*c + kerns.eval(fsrcinfo,targinfo)*fstrengths;

% solve

start = tic;
mu = gmres(sysaug,rhs,[],1e-12,200);
t1 = toc(start);
fprintf('%5.2e s : time for dense gmres\n',t1)

% 2. the source strengths are the fluxes through the holes

alpha = W*mu;
err = max(abs(alpha - c));
fprintf('max |alpha_j - c_j|: %5.2e\n',err);
assert(err < 1e-9);

% 3. the representation reproduces the field in the fluid (error measured
% as above, at the level of cparams.eps)

opts = [];
opts.usesmooth = false;
opts.verb = false;
u = chunkerkerneval(chnkr,kerns,mu,targets,opts) + kernsrc.eval(xinfo,targinfo)*alpha;
relerr = norm(u - uex)/(sqrt(chnkr.nch)*norm(uex));
fprintf('augmented integral equation: relative error %5.2e\n',relerr);
assert(relerr < 1e-10);


end
