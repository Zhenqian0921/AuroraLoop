function s=M03(n,nz,t,source)
% 三维体心有限体积，source 为方形热源边长 m
if nargin<1, n=30; end
if nargin<2, nz=6; end
if nargin<3, t=.003; end
if nargin<4, source=.04; end
s=plate(n,nz,t,false,source);
end
