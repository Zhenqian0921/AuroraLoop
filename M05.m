function s=M05(N,flow)
% 轴向铝壁与一维工质单体耦合，每段用平均液温
if nargin<1, N=40; end
if nargin<2, flow=2; end
assert(flow>0)
C=flow*4200/60; H=1600*.02654/N;
G=167*.1*.003/(.1/N);
I=speye(N); S=sparse(2:N,1:N-1,1,N,N);
% 未知量为相对入口的壁温、各段出口温度
K=[G*lineK(N)+H*I,-H*(I+S)/2;-H*I,C*(I-S)+H*(I+S)/2];
q=1000/N*ones(N,1);
y=K\[q;zeros(N,1)];
s.wall=40+y(1:N); s.fluid=[40;40+y(N+1:end)];
s.exchange=H*(s.wall-(s.fluid(1:N)+s.fluid(2:end))/2);
s.balance=C*(s.fluid(end)-40)-sum(q);
s.interface=max(abs(s.exchange-C*diff(s.fluid)));
end
