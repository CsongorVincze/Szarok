# Otthoni mérés – síphangok Fourier-analízise

A változtatható hosszúságú síp hangfelvételeinek Fourier-analízise, magyar feliratú ábrákkal és exportált FFT-adatokkal.

## Mappák

- `Leiras.png`: mérési feladatok.
- `mrs/`: eredeti hangfelvételek.
- `4_feladat/adatok/`: a feldolgozóprogram bemeneti felvételei.
- `4_feladat/output/`: felvételenként egy mappa, benne teljes FFT-ábra, idő–frekvencia spektrogram, a három legerősebb csúcs és szükség esetén az alaphang nagyítása, valamint CSV-adatok.
- `4_feladat/output/README.md`: részletes módszertan és fájlleírás.
- `4_feladat/output/jegyzokonyv_szoveg.md`: jegyzőkönyvbe illeszthető szöveg.

## Újragenerálás

Python 3, NumPy, Matplotlib, valamint a PATH-on elérhető `ffmpeg` és `ffprobe` szükséges.

```bash
python3 -m pip install -r requirements.txt
python3 4_feladat/feldolgozas.py
```

A beltéri felvételeket teljes hosszukban dolgozzuk fel. Kizárólag a kültéri felvételnél hagyjuk ki a beszédet tartalmazó részeket. A feldolgozás Hanning-ablakos, átfedő FFT-k átlagolását használja. A kiválasztott kültéri időszakaszok és a feldolgozás paraméterei az eredmények között megtalálhatók.

A korábbi eredményeket a helyi `4_feladat/archiv/` őrzi; ezek és a gyorsítótárak nem részei a verziókezelésnek.
