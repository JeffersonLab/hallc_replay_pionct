T->Draw("T.coin.pT1_tdcTimeRaw>>h_all(400,1500,4500)","","hist")
T->Draw("T.coin.pT1_tdcTimeRaw>>h_mult(400,4500,9000)",
"T.coin.pT1_tdcMultiplicity==<EXPECTED>","hist same")
