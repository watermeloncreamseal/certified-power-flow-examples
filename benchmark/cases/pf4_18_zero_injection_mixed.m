function mpc = pf4_18_zero_injection_mixed
%% 4-bus complete, mixed-sign lines, zero injection: 18 real of 20
%% Lossless all-PV network; certified solution count in README.
mpc.version = '2';
mpc.baseMVA = 100;
%% bus_i type Pd Qd Gs Bs area Vm Va baseKV zone Vmax Vmin
mpc.bus = [
	1	3	0	0	0	0	1	1	0	110	1	1.1	0.9;
	2	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	3	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
	4	2	0	0	0	0	1	1	0	110	1	1.1	0.9;
];
%% bus Pg Qg Qmax Qmin Vg mBase status Pmax Pmin
mpc.gen = [
	1	0	0	9999	-9999	1	100	1	9999	-9999;
	2	0	0	9999	-9999	1	100	1	9999	-9999;
	3	0	0	9999	-9999	1	100	1	9999	-9999;
	4	0	0	9999	-9999	1	100	1	9999	-9999;
];
%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax
mpc.branch = [
	1	2	0	-0.717170275587022	0	0	0	0	0	0	1	-360	360;
	1	3	0	0.6873943560799	0	0	0	0	0	0	1	-360	360;
	1	4	0	1.06432005381202	0	0	0	0	0	0	1	-360	360;
	2	3	0	-0.83075936390417	0	0	0	0	0	0	1	-360	360;
	2	4	0	5.93440112990998	0	0	0	0	0	0	1	-360	360;
	3	4	0	1.19179993969492	0	0	0	0	0	0	1	-360	360;
];
