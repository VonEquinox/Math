from pathlib import Path
W=Path(__file__).resolve().parent
s=(W/'qa_m43_unique.py').read_text().replace("['pairlook','unique']","['pairlook','marked']").replace('rank8_m43_unique_qa','rank8_m43_marked_qa').replace('UNIQUE-CAP','WITNESS-DUAL').replace('native calls/nontriv/hits','native mark checks/rejects/mark-count-only rejects')
exec(compile(s,'qa_m43_marked_sources','exec'))
