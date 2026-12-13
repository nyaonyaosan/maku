# MAKU

**[ブラウザで MAKU を開く](https://nyaonyaosan.github.io/maku/)**

透過率 T と反射率 R の測定スペクトルから、垂直入射の単層膜モデルで膜厚、屈折率 n、消衰係数 k、吸収係数 α を推定するブラウザアプリです。

CSV・TSV・TXTで、波長（nm）、T、Rの列を読み込みます。測定ファイルはブラウザ内で処理します。

公開版の基板は、[Malitson (1965)](https://doi.org/10.1364/JOSA.55.001205) の式で計算した溶融シリカ（SiO₂、210–3710 nm、20 °C、k=0近似）と、一定の n・k を入力する CUSTOM に対応します。

## GitHub Pages

このフォルダの内容をリポジトリのルートに配置し、Settings → Pages で「Deploy from a branch」、`main`、`/ (root)` を選択します。アプリはビルド不要です。
