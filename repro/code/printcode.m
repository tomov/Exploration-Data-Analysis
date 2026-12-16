% little script to print code to output
% used for reproducibility (e.g. to know which version of the code produced which output)

if isdeployed; return; end  % [uep-repro PATCH P-PRINTCODE] source files are not readable inside a compiled CTF
S = dbstack();
p = S(2).file;
disp(['--------------------- BEGIN FILE ', p, '-------------------']);
code = fileread(p);
disp(code);
disp(['--------------------- END FILE ', p, '-------------------']);


