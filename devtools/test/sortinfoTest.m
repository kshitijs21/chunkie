sortinfoTest0();


function sortinfoTest0()

%SORTINFOTEST
%
% Tests sortinfo directly on chunkers made of closed components. For
% [inds,adjs,info] = sortinfo(chnkr) it checks
%
%   - inds is a permutation of 1:nch, info.nchs adds up to nch, ier = 0
%   - adjs has the sorted form: a component made of the sorted chunks
%     i0:i1 has adjs(:,i0:i1) = [circshift(i0:i1,1); circshift(i0:i1,-1)]
%   - adjs is consistent with the input chunker: sorted chunk i is input
%     chunk inds(i), and its neighbours in adjs are its neighbours in
%     chnkr.adj, renumbered by inds
%
% on
%
%   1. a disk with many small holes (one closed component per hole, more
%      than 1000 components for l = 20)
%   2. the same chunkers with the chunks randomly permuted, so that they
%      are not presorted (merge outputs a sorted chunker)
%   3. a circle with two holes of different sizes, randomly permuted

iseed = 8675309;
rng(iseed);

% 1. and 2. disk with many holes, as built and randomly permuted

ls = [10 20];

for j = 1:length(ls)

    [chnkr, nholes] = get_chunker(ls(j));
    ncomp = nholes + 1;

    check_sortinfo(chnkr, ncomp);

    chnkrp = permute_chunks(chnkr, randperm(chnkr.nch));
    check_sortinfo(chnkrp, ncomp);

end

% 3. circle with 9 chunks and two holes with 4 and 6 chunks, randomly
% permuted

circfun = @(t) [cos(t(:).');sin(t(:).')];

chnkr1 = chunkerfuncuni(circfun, 9);

chnkr2 = 0.25*chunkerfuncuni(circfun, 4);
chnkr2 = chnkr2.reverse();
chnkr2 = [-0.45,0.0] + chnkr2;

chnkr3 = 0.25*chunkerfuncuni(circfun, 6);
chnkr3 = chnkr3.reverse();
chnkr3 = [0.45,0.0] + chnkr3;

chnkr = merge([chnkr1, chnkr2, chnkr3]);
chnkrp = permute_chunks(chnkr, randperm(chnkr.nch));

check_sortinfo(chnkrp, 3);

end

%%

function check_sortinfo(chnkr, ncomp)
% check the output of sortinfo on chnkr, which has ncomp closed components

nch = chnkr.nch;
[inds, adjs, info] = sortinfo(chnkr);

assert(info.ier == 0);
assert(info.ncomp == ncomp);
assert(isequal(sort(inds(:)), (1:nch).'));

% 1. adjs has the sorted form: component icomp is the sorted chunks ii,
% and adjs(:,ii) = [circshift(ii,1); circshift(ii,-1)]

adjs_expected = zeros(2,nch);
i1 = 0;
for icomp = 1:info.ncomp
    ii = i1 + (1:info.nchs(icomp));
    adjs_expected(:,ii) = [circshift(ii,1); circshift(ii,-1)];
    i1 = ii(end);
end
assert(isequal(adjs, adjs_expected));

% 2. adjs is consistent with the input chunker: sorted chunk i is input
% chunk inds(i), so the input neighbours of inds(i) are inds(adjs(:,i))

assert(isequal(chnkr.adj(:,inds), inds(adjs)));

end


function chnkr = permute_chunks(chnkr, p)
% reorder the chunks of chnkr: new chunk i is old chunk p(i)

nch = chnkr.nch;

pinv = zeros(1,nch);
pinv(p) = 1:nch;

adj = chnkr.adj(:,p);
adj(adj > 0) = pinv(adj(adj > 0));

chnkr.r = chnkr.r(:,:,p);
chnkr.d = chnkr.d(:,:,p);
chnkr.d2 = chnkr.d2(:,:,p);
chnkr.n = chnkr.n(:,:,p);
chnkr.wts = chnkr.wts(:,p);
chnkr.adj = adj;

end


%%

function [chnkr, nholes] = get_chunker(j)
rad = 1; ctr = [0.0;0.0];
circfun = @(t) ctr + rad*[cos(t(:).');sin(t(:).')];



l = j;
k = 1/(4*l);
h = 5*l; 

rmax = 2/h;
nch = max(10, ceil(2*pi/rmax) + 2);

opts = [];
opts.maxchunklen = 1.1;
pref = []; pref.nchmax = 20000;

chnkr1 = chunkerfuncuni(circfun, nch, opts, pref);


chunkerhole0 = k*chunkerfuncuni(circfun, 6);   
chunkerhole0 = chunkerhole0.reverse();
nh = 0;
chunkers(10000,1) = chunker();
chunkers(1) = chnkr1;
ictr = 1;
for i = 0 : l-1
   for j = 0 : l-1
        check1 = [i/l,j/l];
        l1 = norm(check1 + [1/h,1/h]); 
        l2 = norm(check1 + [1/l,0.0] + [-1/h,1/h]);
        l3 = norm(check1 + [0.0,1/l] + [1/h,-1/h]);
        l4 = norm(check1 + [1/l,1/l] + [-1/h,-1/h]);
        if (l1<=1) && (l2<=1) && (l3<=1) && (l4<=1)

            chnkrctr1 = check1 + (1/(2*l))*[1.0,1.0];
            chnkrctr2 = [-1,1].*chnkrctr1;
            chnkrctr3 = [1,-1].*chnkrctr1;
            chnkrctr4 = [-1,-1].*chnkrctr1;
            chnkrhole1 = chnkrctr1 + chunkerhole0;
            chnkrhole2 = chnkrctr2 + chunkerhole0;
            chnkrhole3 = chnkrctr3 + chunkerhole0;
            chnkrhole4 = chnkrctr4 + chunkerhole0;
            chunkers(ictr+1) = chnkrhole1;
            chunkers(ictr+2) = chnkrhole2;
            chunkers(ictr+3) = chnkrhole3;
            chunkers(ictr+4) = chnkrhole4;
            ictr = ictr + 4;
            nh = nh + 4;
         end
    end
end
nholes = nh;
pref = [];
pref.nchmax = chnkr1.nch + 6*nh;

% merge the holes in blocks of 100

nblock = 100;
blocks = chunker();
iblock = 0;
for m0 = 1:nblock:nholes
    m1 = min(m0+nblock-1, nholes);
    holes = chunker();
    for m = m0:m1
        holes(m-m0+1,1) = chunkers(m+1);
    end
    iblock = iblock+1;
    blocks(iblock,1) = merge(holes, pref);
end

% outer circle first, then all the holes
chnkr = merge([chnkr1; blocks], pref);
end

