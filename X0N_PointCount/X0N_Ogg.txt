Psi := function(N)
	S:=Factorization(N);
	psi:=1;
	for i in [1..#S] do
		psi:=psi*(S[i][1]+1)*(S[i][1]^(S[i][2]-1));
	end for;
	return psi,#S;
end function;

FirstCoprime := function (N)
	p:=2;
	while true do
		if N mod p eq 0 then 
			p:=NextPrime(p); 
		else break;
		end if;
	end while;
	return p;
end function;

L:=[];
for i in [201..396] do
	psi,omega:=Psi(i);
	p:=FirstCoprime(i);
	if ((p-1)*psi le 12*7*(p^2+1)-12*2^omega) then
		Append(~L,i);
		i,omega,p,(p-1)*psi/12+2^omega,7*(p^2+1);
	end if;
end for;
L;

// 89 [ 201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215,
216, 217, 218, 219, 221, 222, 223, 224, 225, 226, 227, 228, 229, 232, 233, 234,
235, 236, 237, 239, 240, 241, 242, 243, 244, 245, 246, 247, 248, 249, 251, 253,
254, 256, 257, 259, 261, 262, 263, 265, 267, 269, 270, 271, 275, 277, 281, 283,
287, 289, 293, 295, 299, 301, 305, 307, 311, 313, 317, 319, 323, 331, 337, 343,
347, 349, 353, 359, 361, 367, 373, 379, 383, 389 ]
