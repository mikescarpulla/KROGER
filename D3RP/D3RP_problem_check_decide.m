function D3RP_problem_check_decide(report, where, run_options)
% Acts on a problem checker report (D3RP_problem_check.m):
%   errors    stop the run with one message listing every error
%   warnings  printed with the notes; then the user is asked whether to go
%             on (an answer starting with y goes on), unless
%             run_options.accept_warnings is true; a run that cannot ask
%             (no desktop or GUI) stops
%   notes     printed only
% where: the solver's name, at the start of every message.
% run_options (optional struct):
%   accept_warnings  go on after warnings without asking (default false)
%   ask              function handle replacing input() (tests): answer = ask(prompt)
% pyKROGER: pykroger.d3rp.problem_check.decide (same messages).
if nargin < 3 || isempty(run_options)
    run_options = struct();
end
acceptWarnings = isfield(run_options, 'accept_warnings') && run_options.accept_warnings;
if ~isempty(report.errors)
    error('KROGER:problem_check', '%s', [D3RP_problem_check_format(report, where), newline, 'Fix the errors above and run again.'])
end
hasPrintout = ~isempty(report.notes) || ~isempty(report.warnings);
if hasPrintout
    printed = D3RP_problem_check_new_report();
    printed.warnings = report.warnings;
    printed.notes = report.notes;
    fprintf('%s\n', D3RP_problem_check_format(printed, where));
end
if isempty(report.warnings)
    return
end
if acceptWarnings
    fprintf('%s: going on despite the warnings (accept_warnings)\n', where);
    return
end
hasAsk = isfield(run_options, 'ask') && ~isempty(run_options.ask);
if hasAsk
    ask = run_options.ask;
else
    if ~local_can_ask()
        error('KROGER:problem_check', '%s: the problem check gave warnings and this run cannot ask whether to go on; run with run_options.accept_warnings = true to go on anyway', where)
    end
    ask = @(prompt) input(prompt, 's');
end
answer = lower(strtrim(char(ask(sprintf('%s: go on despite these warnings? [y/N] ', where)))));
if ~strncmp(answer, 'y', 1)
    error('KROGER:problem_check', '%s: stopped after the problem check warnings', where)
end
end


function canAsk = local_can_ask()
% MATLAB desktop, or Octave with its GUI
isOctave = exist('OCTAVE_VERSION', 'builtin') ~= 0;
if isOctave
    canAsk = isguirunning();
    return
end
canAsk = usejava('desktop');
end
