function mpc = pf4_all20_injections
%% 4-bus complete, inductive lines, small injections: all 20 solutions real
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
	2	0.41	0	9999	-9999	1	100	1	9999	-9999;
	3	0.155	0	9999	-9999	1	100	1	9999	-9999;
	4	0.019	0	9999	-9999	1	100	1	9999	-9999;
];
%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax
mpc.branch = [
	1	2	0	0.942595909133754	0	0	0	0	0	0	1	-360	360;
	1	3	0	0.977230528681716	0	0	0	0	0	0	1	-360	360;
	1	4	0	0.980872976949485	0	0	0	0	0	0	1	-360	360;
	2	3	0	1.02009588901357	0	0	0	0	0	0	1	-360	360;
	2	4	0	1.02218133496882	0	0	0	0	0	0	1	-360	360;
	3	4	0	1.06643915964594	0	0	0	0	0	0	1	-360	360;
];
