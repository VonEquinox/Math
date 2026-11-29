# 七维七重，现场冷复验账本（阶段历史）

**最终状态：** 后续所有原始切图均已独立冷闭，见 [精确值 \(f(7,7)=20\) 的主稿](SEVEN_7_7_EXACT_20_ZH.md)。本账本保留当时逐阶段整理的截点。

沿用原生八增强标签，掩码位从 `01,02,…,07,12,…,67` 依次编号。所有整图结论以独立冷验并见零未决为准；发现程序的 `OPEN`、候选价或某一个真商子档不算排掉整图。

主问题目前仍为 \(19\le f(7,7)\le20\)。以前先排完五切以下；计及已核回工作的局部图类，恢复之初尚57个图。冻结 [frozen6.json](certificate_examples/seven19_promotion/frozen6.json) 只余6个（六切3，七切3，八切0）。冻结文件中的已排图来自更早通过的终端，不依赖之后才启动的外层分支。

## 从冻结17到冻结10

以下所有结果是完整原生图，而非只查极大化时尚未排标准楔的模型。六、七切的全局极大非切化由[楔全排](SEVEN19_NO_WEDGES_ZH.md)和[全维精确楔分类](EXACT_NONCUT_WEDGE_NORMAL_FORM_ZH.md)授权；八切也用同一正规化。

| 真切数 | 图 | 已冷验终端整数价 | 直接重放入口 |
|---:|---:|---:|---|
| 7 | 219169796 | 1424 | promotion tree, hullpure, frozen26 |
| 6 | 15400960 | 1335 | triple tree, 已证任意分区饱和，有750个真正四维商奖励 |
| 8 | 206598145 | 2972 | 双尾指定商分档：恰7的940 + 至少8的2032，另17几何叶 |
| 7 | 185205252 | 1066 | triple tree, 有616个真正四维奖励 |
| 6 | 174195200 | 448 | triple tree, 有173个真正四维奖励 |
| 7 | 206962816 | 758 | triple tree, 有455个真正四维奖励 |
| 6 | 153158672 | 415 | triple tree, 有194个真正四维奖励 |

环境变量 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`。假定当前目录内有 `astra_max_plane`、借用的低维目录及 `true4d` 精确表；每条命令须有不同可写新工作目录。下面变量只为简洁：

```sh
A=astra_max_plane
D=$A/certificate_examples
T=$A/verification_logs/frozen_atlas83.tsv
P=$D/seven19_promotion

python -B "$A/seven19_promotion_tree.py" replay 219169796 "$T" \
  "$P/g219169796hv" "$P/frozen26.json" /tmp/7dv-219169796 7 hullpure
python -B "$A/seven19_triple_tree.py" replay 15400960 \
  "$D/seven19_saturated_exchange/15400960" /tmp/7dv-15400960 7 3 0 1 2 1
python -B "$A/seven19_last_eight_replay.py" /tmp/7dv-all-eight
python -B "$A/seven19_triple_tree.py" replay 185205252 \
  "$D/seven19_saturated_exchange/185205252" /tmp/7dv-185205252 7 3 0 1 2 1 1
python -B "$A/seven19_triple_tree.py" replay 174195200 \
  "$D/seven19_signed_loss/174195200" /tmp/7dv-174195200 7 3 0 1 2 1 1 8
python -B "$A/seven19_triple_tree.py" replay 206962816 \
  "$D/seven19_saturated_exchange/206962816" /tmp/7dv-206962816 7 3 0 1 2 1 1
python -B "$A/seven19_triple_tree.py" replay 153158672 \
  "$D/seven19_saturated_exchange/153158672" /tmp/7dv-153158672 7 3 0 1 2 1 1
```

历史 `174195200` 命令的参数8只让发现端尝试带符号丢面；其最终冷重放没有实际非零罚项，不能称该图“靠负价才决定”。该工具已从别的真七维分支自然生成、独立冷复验，详见[任意分区的带符号联合容量](SEVEN19_ARBITRARY_SATURATION_ZH.md)。

两支八切一起验证才计为整图；而完全消除八切也不等于排除六、七切的剩余十个。

## 从冻结10到冻结6：原生四图的联合容量证

| 真切数 | 图 | 严格原生整数价 | 用真四维商 | 用实际非零丢面罚价 |
|---:|---:|---:|---:|---:|
| 6 | 50628672 | 1643 | 731 | 0 |
| 6 | 201916936 | 1231 | 509 | 277 |
| 6 | 206962688 | 1897 | 1130 | 0 |
| 7 | 206700808 | 1178 | 646 | 0 |

以前的 frozen10.json 仍固定不变。自动读取完整冷验末行并生成下一冻结是：python -B astra_max_plane/seven19_frozen_from_cold.py replay58 --write。前序所有步骤不依赖新增的任意四折正价目录。

    A=astra_max_plane; D=$A/certificate_examples
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    for g in 50628672 206962688 206700808; do
        python -B "$A/seven19_triple_tree.py" replay "$g" \
          "$D/seven19_saturated_exchange/$g" "/tmp/7d-cold-$g" 7 3 0 1 2 1 1
    done
    python -B "$A/seven19_triple_tree.py" replay 201916936 \
      "$D/seven19_signed_loss/201916936" /tmp/7d-cold-201916936 7 3 0 1 2 1 1 8

负丢面罚的低维上限是对同一批待选原生行的联合约束。三个独立实终端反测中，删去负项且保持其它价不变，有两个严格分离失败；因此不可把这种非饱和丢面价格解释为纯显示字段。
