function s=M04(flow,Q,N)
% 单块冷板，流量 L/min，均匀加热，温度在控制体面上
if nargin<1, flow=2; end
if nargin<2, Q=1000; end
if nargin<3, N=40; end
validateattributes(flow,{'numeric'},{'scalar','positive','finite'})
C=flow*4200/60;
s.x=linspace(0,.1,N+1);
s.T=40+[0 cumsum(repmat(Q/N,1,N))]/C;
s.balance=C*(s.T(end)-40)-Q;
end
