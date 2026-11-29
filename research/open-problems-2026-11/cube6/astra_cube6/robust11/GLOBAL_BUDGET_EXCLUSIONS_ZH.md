# 不预设切图的进一步双欠预算排除

本页只考察27面总欠2的假设，在[全单位化](TWO_PURE_UNIT_ZH.md)后、完全不规定切面多少。七标号记法中，$B$ 为正二元超额总重，$C$ 为正三元超额总重；$P,Q$ 中不放任何已标负的原生点。下面不是只排了某个切数。

1. 弱单元 + 弱三元时，两个相含/相离轨道的 $B=0$ 都失败（795及1391个通用高型候选，分别1101、2055个低层树节点，零完成；`two-mixed/1-{14,7}-b0{-low,}.log`）。$B=5$ 两轨道也失败。不论切图，必有 $1\le B\le4$。这些结论不自动给弱二元同界。
2. 两份欠在同一单元时，其他六个单元全部恰11，不可能有且仅有一项正单元。全单位化已从谐权及八项装饰排除两份或更多正单元。若仍有一份，$2B+C=13$。全部七个 $B=0,\ldots,6$ 的通用高层数是8、419、117、465、42、5、0。精确下层1056个输入，原程序1350节点、独立原生程序1353节点，均无四阶完成。
3. 两份欠在不同单元时，若另有一个正单元，目前这一页已证 $B=0,1,5,6$ 全无。前两项分别256和446个通用高层；后两项包含在另一组不限定切数的六项通用输入中。

一个容易混淆的文件名是 `p8-unrestricted`：它是为八切排除中途生成，但其输入六项**只有负点、正单元、B**，未固定八条切面、总剩余2111数、任何高型的数量或任何对称布局。六项分别为一单元一三元两轨道且 $B=5$，及双弱单元另有一份正单元（重/异轨道，$B=5$或6）。全286个高型（不限八切的30个）交给只用三种真实低型的精确非负整数反演，原程序500节点，原生独立程序471节点，零四阶潜解。这一事实不能解释成所有双单元分支均不行。

```sh
cd astra_cube6/robust11
c++ -O3 -std=c++17 ../lower_exact.cpp -o replay_low
c++ -O3 -std=c++17 ../lower_relax_independent.cpp -o replay_ind
./replay_low p8-unrestricted-lower.in; ./replay_ind p8-unrestricted-lower.in
python -B snapshot_decorated.py two-decor-ss-large repeat-replay 572 573 574 575 576 577 578
./replay_low repeat-replay-lower.in; ./replay_ind repeat-replay-lower.in
python -B snapshot_decorated.py two-decor-ss-large distinct-replay 911 912
./replay_low distinct-replay-lower.in; ./replay_ind distinct-replay-lower.in
```
完整高型可由 `two_decor.cpp` 配合该文件名的原始 `.in` 从零重造；保留 `*-snapshot.log` 核对每项高型数、记录类型和全部逐项标识。上述核验在当时只截取已完成的原查询，不对尚在运行的后续查询作任何结论。

## 追加：所有正单元现已完全排除

前文第3条所记的中间状态已经完成，双弱异点下剩余 $B=2,3,4$ 产生627、615、62组高型，均不能通过原生第四阶。两弱重合/不同、各自 $B=0,\ldots,6$ 的全14份查询，对应3103个完整高型候选，每一项的整数编号、真实高型清单与低层资料已经对账。精确整数树4387节点、独立逐原面整数树4348节点，均无四阶完成。见 `two-decor-ss-large.log`、`all-positive-single-{snapshot,low,native}.log`。因此任意总欠2例的七个单元都不得有正超额：如果两份欠落在同一单元，该点9重其余6点恰11；若有两不同弱单元，二者各10重其余5点恰11；若仅一份弱在单元，该点10重，其余6点恰11。这一结论是必要条件而非反例存在。

```sh
python -B snapshot_decorated.py two-decor-ss-large full-repeat 572 573 574 575 576 577 578 911 912 913 914 915 916 917
./replay_low full-repeat-lower.in
./replay_ind full-repeat-lower.in
```
