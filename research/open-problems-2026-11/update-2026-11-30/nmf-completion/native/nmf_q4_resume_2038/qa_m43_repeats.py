from pathlib import Path
W=Path(__file__).resolve().parent
s=(W/'qa_m43_unique.py').read_text().replace("['pairlook','unique']","['pairlook','repeat']").replace('rank8_m43_unique_qa','rank8_m43_repeat_qa').replace(r'UNIQUE-CAP (\d+/\d+/\d+)',r'CRITICAL-REPEAT (\d+/\d+)').replace('native calls/nontriv/hits','native active repeat prefixes/forbidden row pairs')
exec(compile(s,'qa_m43_repeat','exec'))
