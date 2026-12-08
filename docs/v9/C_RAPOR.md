# C_RAPOR: assaya bağlı kararlılık politikası, ThermoMPNN duman testi ve laboratuvar anketi

Tarih: 2026-12-08. Bu belge ekip içi mühendislik notudur; yarışma raporu metni değildir. Ön kayıtlı ölçütler `KRITERLER_C_2026-12-08.md` dosyasındadır (SHA-256 `486a28a9363e26fd11cf3fc824465464b785d1219f00cdca62ff41a9954b487b`, dosya `KRITERLER_C_2026-12-08.sha256`); sapmalar `SAPMA_C.md` dosyasındadır. Hiçbir sonuç doğrulama değildir; hepsi keşif/ön inceleme etiketlidir. Hiçbir laboratuvar listesi mühürlenmedi, kimseyle iletişime geçilmedi, `mcrc_repo` değiştirilmedi.

## 1. Kısa sonuç

Kararlılık terimi ne skora ne sıra toplamına girer. Varsayılan politika (laboratuvar yanıt vermezse): kararlılık ağırlığı sıfır, kararlılık yuvası yok, ddG vetosu +3,0 kcal/mol eşiğiyle. ThermoMPNN duman testi geçti (ölçütlerin altısı da sağlandı), bu yüzden varsayılan veto bu eşikle etkin kabul edilebilir; ancak bu karar entegratörün ve ekibin kararıdır. Duman testi aracın çalıştığını, işaretin ve yapı eşlemesinin makul olduğunu gösterir; ddG tahminlerinin MCR-C aktivitesi hakkında doğru olduğunu veya vetonun iyileştirici oranını artırdığını göstermez.

## 2. Politika karar tablosu (düzyazı)

Politikanın tek girdisi laboratuvarın iyileştirici eşiğini (>= 1,5 kat WT) tanımlayan birincil okumadır. İkincil okumalar (örneğin yalnız ek bir termal ölçüm) politikayı değiştirmez.

Durum L: tahlil 25-37 C'de, saflaştırılmış enzim veya lizatla özgül aktivite ise. Kararlılık ağırlığı sıfır, kararlılık ödülü yok. Tahmini ddG~ +3,0 kcal/mol'ün üstündeki varyant vetolanır. Mühürlü paketteki sekiz kararlılık yuvası aktivite kolu sayılmaz; bu yuvalar A tasarımının seçici koluna devredilir (paketin yeniden boyutlandırılması ekip ve mentor onayı ve yeni özet ister; burada yalnız politika yazılıdır).

Durum V: hücre içi titre (3HP gibi), 30-37 C. Durum L ile aynı; ek olarak laboratuvardan çözünür fraksiyon okuması istenir, çünkü titre ifade, çözünürlük ve kcat'ı birbirine karıştırır. Not (Liu 2016 düzeltmesi): bu makalenin hücre ekstraktı verisinde WT ile üçlü mutant arasında ifade veya çözünürlük farkı görülmemiştir (Fig. 4C); yani karışıklık bu çalışma için bir bulgu değil, genel bir ihtiyat önlemidir.

Durum H: tahlil 50 C ve üstünde, ya da 50-57 C'de 10 dakika ısıtma sonrası artık aktivite, ya da Tm'e bağlı okuma ise. Kararlılık ağırlığı yine sıfır; ancak zs_rank sırasındaki ardışık 10'luk bloklarda (1-10, 11-20 ve devamı) blok üyeliği sabit tutulup blok içinde tahmini ddG~ küçükten büyüğe dizilir, ddG~ yoksa 0 sayılır. Veto eşiği daha sıkıdır: +1,5 kcal/mol. Kararlılık yuvası en çok dörttür ve yalnız zs_rank'ın üst %20 bandından (12.730 varyantın ilk 2.546'sı), vetolanmamış ve seçici kolda zaten seçilmemiş varyantlar arasından ddG~'si en düşük olanlar alınır. Bu bantın dışından kararlılık yuvası seçilmez.

Belirsiz durum: sıcaklık 38-49 C arasındaysa, belirtilmemişse veya enzim türü (saflaştırılmış, lizat, hücre içi) ayrılmamışsa varsayılan politika uygulanır ve soru yeniden sorulur.

Varsayılan (yanıt yok): kararlılık ağırlığı sıfır, blok içi eşitlik bozma yok, kararlılık yuvası yok, sekiz yuva A tasarımına gider. ddG vetosu duman testi geçtiği için +3,0 eşiğiyle etkin olabilir; geçmeseydi yalnız danışman olurdu. Hedef tarih 20 Aralık 2026; geç yanıt 28 Aralık'a kadar kabul edilir ve yalnız ekip kararıyla uygulanır.

Laboratuvar sonrası işaret sınaması bu bileşenin işi değildir (D bileşeninde). Ön yazılı özet: ölçülen varyantlarda ddG~ ile log(aktivite/WT) arasında Kendall tau ve %90 bootstrap GA; GA tümüyle sıfırın üstündeyse 2. turda en çok %25 yuva esnek tip varyanta, tümüyle altındaysa Durum H eşitlik bozma açılır, aksi halde politika değişmez. Yaklaşık 26 ölçülmüş varyantla yalnız |tau| >= 0,35 saptanabilir (çıkarım); en olası sonuç "karar yok"tur ve bu böyle yazılmalıdır. Beş bilinen iyileştirici hiçbir eşiği veya işareti seçmek için kullanılmaz.

Neden varsayılan sıfır ağırlık: tarama bulgusunda ddG terimi ekleyen ve iyileştirici sıralamasını düzelten bir çalışma bulunmadı; tek bağımsız veri noktası BglB için Carlin 2017'dir (Tm ile log kcat arasında Pearson -0,27, n = 129, tek enzim, zayıf; tarama dosyasından ikinci elden). Liu 2016 düzeltmesine göre iyileştiriciler β-alanin oksotrofisi genetik seçilimi ile 37 C'de bulundu, mutantların optimum sıcaklığı WT'den yüksektir (57 karşı 62-72 C) ve Fig. 3 tahlil sıcaklığı belirtilmemiştir; dolayısıyla "kararlılık-karışıklığı" iddiası doğrulanmamıştır ve bu politika ona dayanmaz. Politikanın dayanağı yalnız şudur: işaret tahlil koşuluna bağlı olabilir ve koşul henüz bilinmiyor.

## 3. ThermoMPNN duman testi

Yöntem. Kod: Kuhlman-Lab/ThermoMPNN, MIT lisansı, commit 370f76ec62bd929f7425e311d8df04a0d094990f; ağırlık `models/thermoMPNN_default.pt` ve ProteinMPNN ağırlıkları depodadır. Toplam indirme yaklaşık 236 MB (depo 218 MB, ek bağımlılıklar 18 MB), sınır 500 MB altında. Yapı yerelde vardı (PDB 8J2B, zincir A, 562-1219 arası 653 çözülmüş kalıntı; 1202-1206 yapıda çözülmemiş; ligand ve su çıkarıldı). Tüm 19 ikame, 653 konumda: 12.407 tahmin. GPU kilidi (`gpu_valid.lock`) altında çalıştı ve bırakıldı.

Numara eşlemesi. A9WIU3 numaralandırması ile yapı numarası aynıdır (sapma 0). Yapıdaki 653 kalıntının harfi `variants.csv` içindeki wt harfi ile 653/653 aynı; aracın çıktısındaki wt harfi de yapı harfi ile 653/653 aynı. ThermoMPNN konumu dizi indeksi olarak verir; A9WIU3 numarası = indeks + 562. `variants.csv` içindeki 12.730 varyanttan 323'ü (550-561 ve 1202-1206 konumları) yapıda olmadığı için ddG~ taşımaz; bunlar vetolanmaz (NA). Eşleme dosyası: `C/mapping_8J2B_A9WIU3.csv`.

Kaynak. Toplam süre 13,2 sn (model yükleme 0,37 sn, çıkarım 6,0 sn; ilk çalıştırmada 14,7 sn); tepe çalışma kümesi 1,38 GB; tepe işlem taahhüt belleği 3,99 GB; tepe GPU belleği (torch ayrılan değil, kullanılan) 0,37 GB, ayrılan 0,51 GB; GPU RTX 4070 Laptop. Hepsi 8 GB sınırının altında ve dakika sınırının çok altında. İki çalıştırmanın çıktısı aynı (deterministik).

Kontroller (yalnız yapıdan ve ikameden tanımlandı; RSA Shrake-Rupley ile). Pozitif = kararsızlaştırıcı.
Gömülü hidrofobik kalıntının yüklüye çevrilmesi (K1): n = 736 (184 konum), medyan +2,28 kcal/mol, varyantların %99,6'sı pozitif.
Gömülü kalıntının prolin olması (K2): n = 280, medyan +2,40, %99,6 pozitif.
Gömülü kalıntının glisin olması (K3): n = 270, medyan +2,03, %99,6 pozitif.
Yüzeyde polar veya yüklü ikameler (K4, negatif kontrol): n = 471 (65 konum), medyan +0,27, %80,0 pozitif.
K1 ile K4 medyan farkı 2,01 kcal/mol; Mann-Whitney tek yönlü p = 7e-175.
Altı ölçütün (çalışma ve kapsama %100; eşleme %100; işaret ve büyüklük; ayrım; kaynak; işaret kuralı) hepsi sağlandı. Sonuç etiketi: GEÇTİ. Sonuç dosyası: `C/smoke_result.json`.

Yorum sınırları (çıkarım). Bu test zayıf bir testtir: gömülü hidrofobik kalıntıyı yükle değiştirmenin kararsızlaştırıcı olduğunu bilen her model geçer. Test, ddG~ değerlerinin MCR-C için doğru olduğunu söylemez. Ölçek konusunda iki not: tüm 12.407 tahminin medyanı +1,01 kcal/mol, %5-%95 aralığı -0,16 ile +2,71, en büyük değer +4,16; yani modelin çıktısı pozitife kaymış ve sıkışmıştır, bu yüzden +3,0 eşiği çok az varyantı, +1,5 eşiği çok varyantı eler. Ayrıca zs_rank ile ddG~ arasında Spearman 0,33 vardır (iyi zs_rank daha düşük ddG~): PLM skoru kararlılık bilgisinin bir kısmını zaten taşıyor, bu yüzden veto kısmen yinelemelidir.

## 4. Betimsel sonuçlar (etiketsiz; karar için değil)

+3,0 vetosu 12.730 varyantın 238'ini (%1,9) eler; zs_rank ilk-26'da 2, ilk-100'de 2, üst %20 bandında (2.546) 12 varyant (%0,5). Yani zs_rank sıralaması yüksek ddG~'li varyantları zaten büyük ölçüde dışarıda bırakıyor; veto az değişiklik yapar (kuru çalıştırmada ilk-26'nın 24'ü aynı kalır).
+1,5 vetosu 4.061 varyantı (%31,9) eler; ilk-26'da 6, ilk-100'de 13, üst %20 bandında 409 (%16,1). Kullanılabilirlik koruması (ölçütte yazılı: +3,0 için > %40, +1,5 için > %60 elerse ölçek uyuşmazlığı) tetiklenmedi.
Durum H kuru çalıştırması: blok içi sıralama ve veto sonrası ilk-26'nın 20'si zs_rank ilk-26 ile aynı; en çok 4 kararlılık yuvası adayı zs_rank 885-2461 aralığından çıkıyor (üst %20 bandının içi). Bu yalnız aracın çalıştığını gösterir; bir liste değildir ve mühürlenmemiştir.
Araç: `D:\ISEF2\mcrc_v9\thermompnn\stability_policy.py` (test: `test_stability_policy.py`, geçti); girdi olarak varyant tablosu, durum ve duman testi sonucu alır. Tüm varyantların ddG~ tablosu `C/ddg_tilde_12730_variants.csv`. Bilinen iyileştirici ve ölü varyantların satırlarına bu bileşende tek tek bakılmadı.

## 5. Ölçüt sonuçları ve sapmalar

Ön kayıtlı kill ölçütlerinden hiçbiri tetiklenmedi: kurulum çalıştı, işaret doğru, kaynak sınırı aşılmadı, kullanılabilirlik koruması tetiklenmedi. Bu yüzden veto danışman değil (ölçüte göre) etkin olabilir. Sapmalar `SAPMA_C.md` içinde: RSA tablosunun modül yolu düzeltmesi, `wandb` için boş kısmi modül ve ayrı bağımlılık klasörü, ilk çalıştırmadaki bellek ölçüm hatası ve tekrar çalıştırma, kimlik satırları, pickle ağırlık notu. Hiçbir sapma eşiği veya kuralı sonuca göre değiştirmedi.

## 6. Laboratuvar anketi (ekip daha sonra gönderebilsin diye; bu belge kimseye göndermedi)

Aşağıdaki sorular kararlılık politikasını (sorular 1-4), iyileştirici tanımının güvenilirliğini (5-7) ve konum kapsamını (8-9) belirler. Gönderim zamanı ve yolu ekibe aittir.

1. Tahlil sıcaklığı nedir? Bir veya iki sıcaklık varsa hangisi iyileştirici eşiğini (WT'ye göre >= 1,5 kat) tanımlayan birincil okumadır? Önceki yayınlarda 57 C (Liu 2013), yaklaşık 25 C (Kabasakal 2024) ve Liu 2016'da belirtilmemiş bir sıcaklık geçiyor; sizin tahlilinizin sıcaklığı kesin olarak ne olacak?
2. Okuma saflaştırılmış enzim, hücre lizatı veya hücre içi 3HP titresi midir? Tampon ve pH nedir?
3. Okuma çözünür proteine normalleştirilecek mi (SDS-PAGE veya Western ile)? Normalleştirme yoksa eklenebilir mi? İfade konağı, ifade sıcaklığı ve yapı nedir (MCR-C 550-1219 tek başına mı, MCR-N ile birlikte mi; etiket)?
4. İlk turda iki ek okuma eklenebilir mi: (i) 50-57 C'de 10 dakika ısıtma sonrası artık aktivite veya nanoDSF Tm, (ii) çözünür fraksiyon? Tur başına yaklaşık bir iş günü ek emek gerektirir.
5. Tekrar sayısı kaçtır ve WT'nin değişim katsayısı (CV) nedir? 1,5 kat eşiği aynı plakadaki WT'ye göre mi tanımlanıyor, yoksa sabit bir WT değerine göre mi? Bu gürültüyle 1,5 kat fark güvenle ayırt edilebilir mi?
6. Her plakada WT kontrolü bulunacak mı? Önerilen kontroller: WT, üçlü mutant, K1106R (bilinen iyileştirici), R773A veya Y731A (bilinen ölü varyant), boş vektör veya enzimsiz kontrol.
7. Substrat ve kofaktör derişimleri (malonil-CoA, NADPH) Km'ye göre nedir (WT Km'nin ikincil kaynaktan değeri 75 µM; doğrulayabilir misiniz)?
8. Liu 2016 doymuş mutajenez kütüphanesinde 940, 1106 ve 1114 konumlarındaki ikamelerin kaçı tarandı ve kapsama oranı bilinebiliyor mu? Makaleye göre iki tur genetik seçilimden sonra 137 koloni saflaştırıldı; diğer ikamelerin (örneğin N940L, N940F, N940I, N940A, K1106A, S1114T, S1114A) taranıp taranmadığı ek dosyada (supplement) yer alıyor mu? Ek dosyaya erişimimiz yoksa kütüphane veya yazarlar aracılığıyla istenebilir mi?
9. Liu 2016 Fig. 3 özgül aktivite ölçümleri hangi sıcaklıkta yapıldı (altyazıda belirtilmemiş)? Kullanacağınız yapı çözeltide monomer mi dimer mi (SEC verisi var mı)?

## 7. Dürüstlük notları

Bu bileşen performans iddiası taşımaz. En olası sonuç, ddG vetosunun mevcut zs_rank sıralamasını az değiştirmesidir (kuru çalıştırma: ilk-26'nın 24'ü aynı). Duman testinin geçmesi, aracın MCR-C aktivitesini öngördüğü anlamına gelmez. Politika varsayılan olarak mevcut sisteme (zs_rank ve güvenlik filtresi) yakın kalır; her bozulma varsayılana döner. Liu 2016 düzeltmesi dikkate alındı: kararlılık-karışıklığı iddiası doğrulanmamıştır.

## 8. Dosyalar

`D:\ISEF2\Plan\Plan_v9\KRITERLER_C_2026-12-08.md` ve `.sha256`; `SAPMA_C.md`; `C_RAPOR.md`; `C\smoke_result.json`; `C\smoke_run_metrics.json`; `C\thermompnn_8J2B_ssm.csv`; `C\mapping_8J2B_A9WIU3.csv`; `C\ddg_tilde_12730_variants.csv`; `C\policy_dryrun_summary.json`. Kod: `D:\ISEF2\mcrc_v9\thermompnn\` (prep_structure.py, run_smoke.py, analyze_smoke.py, stability_policy.py, test_stability_policy.py; `ext` ThermoMPNN kopyası, `deps` bağımlılıklar, `work` ara dosyalar).
