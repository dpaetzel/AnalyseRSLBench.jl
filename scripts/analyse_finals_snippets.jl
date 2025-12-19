chain = sample(model, NUTS(; adtype=AutoMooncake(; config=nothing)), 500)
chain = sample(model, NUTS(), MCMCSerial(), 500, 1)
