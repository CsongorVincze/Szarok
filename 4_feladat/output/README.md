# Felvételenkénti Fourier-analízis

Minden eredeti felvételhez egy almappa tartozik, az alábbi fájlokkal:

- `01_fft.png`: egyoldalas, Hanning-ablakos, átlagolt FFT-teljesítményspektrum a teljes pozitív frekvenciatartományban.
- `02_spektrogram.png`: kétdimenziós idő–frekvencia ábra, 0–10 kHz között; a szín a relatív teljesítménysűrűséget jelöli.
- `03_fft_nagyitott.png`: a három legerősebb különálló spektrális csúcs környezete, három külön panelen, szükség esetén az alaphang további paneljével. A fél szélesség legalább 100 Hz, illetve a csúcsfrekvencia 15%-a.
- `fft_adatpontok.csv`: az FFT összes frekvenciapontja, teljesítménysűrűsége és relatív dB-értéke; pontosvesszővel tagolt, tizedespontos CSV.

A beltéri felvételeket elejüktől végükig, időbeli vágás, beszédszűrés és hangerőkapuzás nélkül dolgozzuk fel. A rögzített szünetek, hangindítások és lecsengések is megmaradnak. Az FFT-átlagolás teljes, 16 384 mintás ablakokat használ 50% átfedéssel; a végén fennmaradó, teljes ablakot már nem kitöltő minták nem kapnak külön FFT-t. A spektrogram ugyanezt az elvet követi 2048 mintás ablakokkal és 512 mintás lépéssel.

Kizárólag a `Kulteren` felvételnél választottunk ki kilenc síphangszakaszt a beszéd kizárására, a spektrogram vizuális ellenőrzésével. Ezek eredeti kezdő- és végidői a `feldolgozas.json` fájlban szerepelnek. Az FFT minden kiválasztott szakasz teljes ablakait együtt átlagolja; nincs vágási éleken átnyúló FFT-ablak. A spektrogram az eredeti időtengelyen mutatja a kiválasztott részeket, a kihagyott időszakaszok üresek. A kültéri ábra több különböző síphang összesített spektruma.

A legerősebb csúcsot nem azonosítjuk automatikusan alaphangként. Erős fújáskor felharmonikus, kültéren alacsony frekvenciás szélzaj is dominálhat. Az eredeti síphosszhoz tartozó alaphang kb. 440 Hz, de a nagyítások a három legerősebb különálló spektrális csúcsot követik.

Minden FFT-ablak átlagát levonjuk, majd `numpy.hanning` ablakkal súlyozzuk. A négyzetes FFT-amplitúdót a mintavételi frekvencia és az ablak négyzetösszege normálja, az egyoldalas belső pontokat kétszerezzük. A teljesítménysűrűségeket lineárisan átlagoljuk. A dB-skála 10·log10(P/Pmax); a nagyítás ugyanazt a referenciát használja, mint a teljes FFT. Nincs nullákkal feltöltés. A 48 kHz-es felvételek FFT-frekvencialépése 2,9296875 Hz, ami nem standard mérési bizonytalanság. Az amplitúdó nem kalibrált hangnyomás, a skála nem dB SPL; FS a digitális teljes kivezérlést jelöli.

Újragenerálás a projekt gyökeréből: `python3 4_feladat/feldolgozas.py`.
Bemenetek: `4_feladat/adatok/`. Korábbi eredmények és programok: `4_feladat/archiv/`.

Mindhárom ábrán feltüntetjük az átlagolt FFT három legerősebb különálló csúcsának frekvenciáját Hz-ben, erősségük szerinti sorrendben. A jelölések színe narancssárga, lila és zöld. A teljes spektrumon pontok, a spektrogramon szaggatott vízszintes vonalak mutatják őket; a nagyított ábra külön panelekben mutatja a csúcsok környezetét, és szükség esetén további panelen az alaphangot. A spektrogram vonalai az átlagolt FFT csúcsait jelölik, nem időbeli frekvenciakövetést. A lokális maximumok kiválasztásakor legalább 40 Hz távolságot követelünk meg, hogy egy csúcs közeli FFT-pontjait ne számoljuk többször. Ez egyszerű csúcsválasztási szabály, nem automatikus felharmonikus-azonosítás. A három frekvencia az összefoglaló CSV-ben és a feldolgozási JSON-ban is szerepel.

A sípfelvételek nevében szereplő számot a síp hosszának jelöléseként tüntetjük fel az ábrák címében (például „Síp – hossz: 12 cm”). A fájlnevekben szereplő hosszértékek centiméterben értendők. Az `eros` jelölés a fújás erősségének változtatásával készült felvételt jelöli, ezért a címben „változó fújáserősség” szerepel. A `Sip_eros2` végén a 2 a második felvételt jelöli; az eredeti fájl- és mappanevek megmaradtak.

## Alaphang ellenőrzése

Minden spektrogramot vizuálisan ellenőriztünk; a változó fújáserősségű és a kültéri hangok alsó frekvenciatartományát részletesebb spektrogramon is megvizsgáltuk. Az alaphangot az alsó tartós sáv és a magasabb felhangok elhelyezkedése alapján azonosítottuk, majd az ellenőrzött frekvenciasáv FFT-maximumát olvastuk le. Ez felvételenként egy jellemző érték, nem a teljes időbeli frekvenciaváltozás leírása. A program `FUNDAMENTAL_BANDS` táblázata a jelen felvételekhez ellenőrzött keresési tartományokat tartalmazza; új felvételeknél ezeket újra ellenőrizni kell.

Ha az alaphang a három legerősebb csúcs között van, a megfelelő csúcs feliratában „alaphang” szerepel. Ha nincs köztük, a teljes FFT-n piros rombusz és külön felirat, a spektrogramon piros vonal, a nagyított ábrán pedig további panel jelöli. Ez különösen a `Sip_14_eros` (568,4 Hz) és a `Sip_eros2` (442,4 Hz) esetén szükséges.

A kültéri felvétel több különböző síphangot tartalmaz: az első öt kiválasztott szakasz alaphangja kb. 437–439 Hz, az utolsóé kb. 1119 Hz. A közös FFT-ábrán az első csoport közösen átlagolt, 436,5 Hz-es értékét és az utolsó szakasz 1119,1 Hz-es értékét jelöljük. A 6–8. kiválasztott szakaszban az alsó alapmódus nem különül el megbízhatóan; a kb. 1298, 2191 és 3067 Hz-es magasabb módusokból kb. 433–438 Hz-es alapmódus becsülhető. Ezt a spektrogramon kizárólag az érintett időszakaszokon, pontozott piros vonallal és „Becsült alapmódus” felirattal jelöljük. Ez feltételezett 3., 5. és 7. módus alapján kapott becslés, nem közvetlenül mért alaphang, és nem azonos a megszólaló legerősebb hang frekvenciájával.

Az `alaphangok.csv` a felvételenként, kültéren időszakaszonként azonosított értékeket és a becslések megkülönböztetését tartalmazza. A feldolgozási JSON-ban szerepel, hogy a megfigyelt alaphang a három legerősebb csúcs közé tartozik-e.

## A 6 cm-es síp részletes ellenőrzése

A `Sip_6` felvétel korábbi 1133,8 és 1259,8 Hz-es második és harmadik jelölése az alaphang kiszélesedett sávján belüli helyi maximum volt. Ezeket nem értelmezzük külön hangösszetevőként. A teljes felvétel változatlan FFT-adataiban, a spektrogramon ellenőrzött három különálló sávban (900–1500, 3000–4000 és 5400–6400 Hz) olvassuk le a maximumokat: 1198,2; 3600,6; 5862,3 Hz. Az ábrákon ezek „sávmaximum” felirattal szerepelnek. A magasabb két sáv nagyjából az alaphang háromszorosának és ötszörösének környezetében helyezkedik el, de a széles, időben változó sávok maximumait nem kényszerítjük pontos egész számú arányra. Ezek reprezentatív sávmaximumok, nem a teljes nyers spektrum három legnagyobb lokális maximuma. A körülbelül 1,2 kHz-es alaphang azonosítása változatlan. A teljes hangfelvétel és az FFT-adatpontok is változatlanok.
